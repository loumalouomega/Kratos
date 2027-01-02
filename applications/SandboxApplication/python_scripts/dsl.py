"""Pure BSD-3-Clause Kratos Variational Form DSL for SandboxApplication.

Provides a lightweight, UFL-like Python expression language backed by SymPy and
Kratos's native reference geometries (`reference_elements.py`) with ZERO
dependency on UFL, FFCx, or Basix.

Example:
    >>> from KratosMultiphysics.SandboxApplication import dsl
    >>> from KratosMultiphysics.SandboxApplication.forms import SandboxForm
    >>> mesh = dsl.Mesh("Triangle2D6")
    >>> V = dsl.FunctionSpace(mesh)
    >>> u, v = dsl.Coefficient(V), dsl.TestFunction(V)
    >>> k, f = dsl.Constant(mesh), dsl.Constant(mesh)
    >>> F = (k * dsl.inner(dsl.grad(u), dsl.grad(v)) - f * v) * dsl.dx
    >>> form = SandboxForm(F, unknown=u, variables={u: KM.TEMPERATURE},
    ...                    constants={k: ("Properties", KM.CONDUCTIVITY), f: ("Properties", KM.HEAT_FLUX)})
"""

from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import itertools
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import sympy as sp

from .geometry_maps import ALL_GEOMETRY_SPECS, GEOMETRY_SPECS, GeometryMapSpec, get_geometry_spec_for_basix


_COUNTER = itertools.count(0)


def _next_id() -> int:
    return next(_COUNTER)


# Registry mapping pointwise SymPy value symbols -> tuple of spatial gradient SymPy symbols
# so `grad(expr)` can differentiate arbitrary compound expressions via the exact chain rule.
_SYMBOL_GRAD_MAP: Dict[sp.Symbol, Tuple[sp.Symbol, ...]] = {}
_SYMBOL_MESH_MAP: Dict[sp.Symbol, "Mesh"] = {}
_SYMBOL_OWNER_MAP: Dict[sp.Symbol, Any] = {}
_SYMBOL_RESTRICT_MAP: Dict[Tuple[sp.Symbol, str], sp.Expr] = {}


class _DslMatrix(sp.Matrix):
    """SymPy Matrix subclass supporting UFL-like interior-facet restriction `expr('+')` / `expr('-')`."""

    def __call__(self, side: str):
        return restrict(self, side)


class Mesh:
    """Reference mesh domain identifying a supported Kratos cell geometry."""

    def __init__(self, geometry_or_cell: str, degree: Optional[int] = None):
        if geometry_or_cell in ALL_GEOMETRY_SPECS:
            self.spec: GeometryMapSpec = ALL_GEOMETRY_SPECS[geometry_or_cell]
        elif degree is not None:
            self.spec = get_geometry_spec_for_basix(geometry_or_cell, int(degree))
        else:
            raise ValueError(
                f"Unknown geometry '{geometry_or_cell}'. Pass a Kratos geometry name "
                f"({sorted(ALL_GEOMETRY_SPECS.keys())}) or (cell_name, degree)."
            )
        self.geometry_name: str = self.spec.kratos_name
        self.dim: int = self.spec.dim
        self.tdim: int = self.spec.topological_dim
        self.degree: int = self.spec.degree
        self.num_nodes: int = self.spec.num_nodes

        # Pre-create canonical geometry-level pointwise symbols for this mesh
        self._x_syms = tuple(sp.Symbol(f"__sb_x_{d}", real=True) for d in range(self.dim))
        self._n_syms = tuple(sp.Symbol(f"__sb_n_{d}", real=True) for d in range(self.dim))
        self._n_plus_syms = tuple(sp.Symbol(f"__sb_np_{d}", real=True) for d in range(self.dim))
        self._h_sym = sp.Symbol("__sb_h", real=True)
        self._h_plus_sym = sp.Symbol("__sb_hp", real=True)
        self._h_minus_sym = sp.Symbol("__sb_hm", real=True)
        self._facet_area_sym = sp.Symbol("__sb_farea", real=True)
        self._facet_diam_sym = sp.Symbol("__sb_fdiam", real=True)
        # Symmetric metric tensor G = J^{-T} J^{-1} = iJT * iJT^T
        g_mat = [[None] * self.dim for _ in range(self.dim)]
        gp_mat = [[None] * self.dim for _ in range(self.dim)]
        gm_mat = [[None] * self.dim for _ in range(self.dim)]
        for i in range(self.dim):
            for j in range(i, self.dim):
                gs = sp.Symbol(f"__sb_G_{i}_{j}", real=True)
                gps = sp.Symbol(f"__sb_Gp_{i}_{j}", real=True)
                gms = sp.Symbol(f"__sb_Gm_{i}_{j}", real=True)
                g_mat[i][j] = g_mat[j][i] = gs
                gp_mat[i][j] = gp_mat[j][i] = gps
                gm_mat[i][j] = gm_mat[j][i] = gms
                _SYMBOL_MESH_MAP[gs] = self
                _SYMBOL_MESH_MAP[gps] = self
                _SYMBOL_MESH_MAP[gms] = self
                _SYMBOL_RESTRICT_MAP[(gs, "+")] = gps
                _SYMBOL_RESTRICT_MAP[(gs, "-")] = gms
        self._G_syms = tuple(tuple(row) for row in g_mat)
        self._G_plus_syms = tuple(tuple(row) for row in gp_mat)
        self._G_minus_syms = tuple(tuple(row) for row in gm_mat)

        for d, xs in enumerate(self._x_syms):
            _SYMBOL_MESH_MAP[xs] = self
            _SYMBOL_RESTRICT_MAP[(xs, "+")] = xs
            _SYMBOL_RESTRICT_MAP[(xs, "-")] = xs
        for d, (ns, nps) in enumerate(zip(self._n_syms, self._n_plus_syms)):
            _SYMBOL_MESH_MAP[ns] = self
            _SYMBOL_MESH_MAP[nps] = self
            _SYMBOL_RESTRICT_MAP[(ns, "+")] = nps
            _SYMBOL_RESTRICT_MAP[(ns, "-")] = -nps
        for sym_f in (self._facet_area_sym, self._facet_diam_sym):
            _SYMBOL_MESH_MAP[sym_f] = self
            _SYMBOL_RESTRICT_MAP[(sym_f, "+")] = sym_f
            _SYMBOL_RESTRICT_MAP[(sym_f, "-")] = sym_f
        _SYMBOL_MESH_MAP[self._h_sym] = self
        _SYMBOL_MESH_MAP[self._h_plus_sym] = self
        _SYMBOL_MESH_MAP[self._h_minus_sym] = self
        _SYMBOL_RESTRICT_MAP[(self._h_sym, "+")] = self._h_plus_sym
        _SYMBOL_RESTRICT_MAP[(self._h_sym, "-")] = self._h_minus_sym

    def __repr__(self) -> str:
        return f"Mesh('{self.geometry_name}')"


def _normalize_family(family: str) -> str:
    f = family.strip()
    fl = f.lower()
    if fl in ("lagrange", "cg", "p", "q", "serendipity", "s"):
        return "Lagrange"
    if fl in ("dg", "dp", "dq", "discontinuous lagrange"):
        return "DG"
    if fl in ("rt", "rt1", "raviart-thomas"):
        return "RT"
    if fl in ("n1curl", "n1e", "nedelec"):
        return "N1curl"
    raise ValueError(
        f"Unsupported dsl.FunctionSpace family '{family}'. "
        f"Supported: 'Lagrange', 'CG', 'Serendipity', 'DG', 'RT', 'N1curl'."
    )


def _find_lower_degree_geometry(mesh_spec: GeometryMapSpec, degree: int) -> GeometryMapSpec:
    for cand in ALL_GEOMETRY_SPECS.values():
        if (
            cand.basix_cell == mesh_spec.basix_cell
            and cand.dim == mesh_spec.dim
            and cand.topological_dim == mesh_spec.topological_dim
            and cand.degree == degree
        ):
            return cand
    return get_geometry_spec_for_basix(mesh_spec.basix_cell, degree)


@dataclass(frozen=True)
class SubSpaceSpec:
    """Describes one scalar or vector sub-block within a FunctionSpace / MixedFunctionSpace."""

    mesh: Mesh
    family: str
    degree: int
    shape: Tuple[int, ...]
    kratos_nodes: Tuple[int, ...]

    @property
    def is_piola(self) -> bool:
        return self.family in ("RT", "N1curl")

    @property
    def needs_dof_transform(self) -> bool:
        return self.is_piola

    @property
    def value_size(self) -> int:
        sz = 1
        for d in self.shape:
            sz *= int(d)
        return sz

    @property
    def dofs_per_node(self) -> int:
        return 1 if self.is_piola else self.value_size

    @property
    def num_nodes(self) -> int:
        return len(self.kratos_nodes)

    @property
    def geometry_name(self) -> str:
        if self.family == "DG" and self.degree == 0:
            return f"DG0_{self.mesh.geometry_name}"
        if self.is_piola or self.degree == self.mesh.degree:
            return self.mesh.geometry_name
        return _find_lower_degree_geometry(self.mesh.spec, self.degree).kratos_name


class FunctionSpace:
    """Finite-element space (`Lagrange`/`CG`, `DG`, `RT`, `N1curl`) on a `dsl.Mesh`."""

    def __init__(
        self,
        mesh: Mesh,
        family: str = "Lagrange",
        degree: Optional[int] = None,
        shape: Tuple[int, ...] = (),
    ):
        fam = _normalize_family(family)
        if fam in ("RT", "N1curl"):
            deg = 1 if degree is None else int(degree)
            if deg != 1:
                raise ValueError(f"Native BSD '{fam}' currently supports degree=1, got {deg}.")
            if mesh.spec.basix_cell != "triangle" or mesh.degree < 2:
                raise ValueError(
                    f"Native BSD '{fam}' requires Triangle2D6 mesh (for mid-edge DOFs), got '{mesh.geometry_name}'."
                )
            eff_shape = (mesh.dim,) if not shape else tuple(int(s) for s in shape)
            if eff_shape != (mesh.dim,):
                raise ValueError(f"'{fam}' space has intrinsic vector shape ({mesh.dim},), got {eff_shape}.")
            kratos_nodes = tuple(mesh.spec.basix_to_kratos[3:6])
        else:
            deg = mesh.degree if degree is None else int(degree)
            min_deg = 0 if fam == "DG" else 1
            if deg > mesh.degree or deg < min_deg:
                raise ValueError(
                    f"Space degree {deg} must satisfy {min_deg} <= degree <= mesh.degree ({mesh.degree})."
                )
            eff_shape = tuple(int(s) for s in shape)
            if deg == 0:
                kratos_nodes = (0,)
            elif deg == mesh.degree:
                kratos_nodes = tuple(range(mesh.num_nodes))
            else:
                # Corner vertices in Kratos P2/Q2 geometries always occupy indices 0..num_vertices-1
                sub_spec = _find_lower_degree_geometry(mesh.spec, deg)
                kratos_nodes = tuple(range(sub_spec.num_nodes))

        self.mesh = mesh
        self.blocks: Tuple[SubSpaceSpec, ...] = (
            SubSpaceSpec(
                mesh=mesh,
                family=fam,
                degree=deg,
                shape=eff_shape,
                kratos_nodes=kratos_nodes,
            ),
        )
        self.is_mixed = False

    @property
    def value_size(self) -> int:
        return sum(b.value_size for b in self.blocks)


class MixedFunctionSpace:
    """Product of two or more `FunctionSpace`s (equal-order or mixed-order Taylor-Hood)."""

    def __init__(self, mesh: Mesh, spaces: Sequence[FunctionSpace]):
        if len(spaces) < 2:
            raise ValueError("MixedFunctionSpace requires at least 2 sub-spaces.")
        blks: List[SubSpaceSpec] = []
        for s in spaces:
            if s.mesh.geometry_name != mesh.geometry_name:
                raise ValueError("All sub-spaces in MixedFunctionSpace must share the same Mesh geometry.")
            blks.extend(s.blocks)
        self.mesh = mesh
        self.blocks: Tuple[SubSpaceSpec, ...] = tuple(blks)
        self.sub_spaces: Tuple[FunctionSpace, ...] = tuple(spaces)
        self.is_mixed = True

    @property
    def value_size(self) -> int:
        return sum(b.value_size for b in self.blocks)


def _as_expr_object(syms: List[sp.Symbol], shape: Tuple[int, ...]):
    """Convert flat list of SymPy symbols into a scalar `sp.Symbol` or `_DslMatrix`."""
    if not shape:
        return syms[0]
    if len(shape) == 1:
        return _DslMatrix(shape[0], 1, lambda i, _: syms[i])
    if len(shape) == 2:
        r, c = shape
        return _DslMatrix(r, c, lambda i, j: syms[i * c + j])
    raise ValueError(f"Unsupported tensor shape {shape}.")


class _FieldBase:
    """Base for `Coefficient`, `TestFunction`, and `TrialFunction` carrying pointwise symbols."""

    def __init__(self, space: Union[FunctionSpace, MixedFunctionSpace], prefix: str, name: Optional[str] = None):
        self._id = _next_id()
        self._prefix = prefix
        self.space = space
        self.mesh = space.mesh
        self.name = name or f"{prefix}{self._id}"
        dim = self.mesh.dim

        self._block_val_syms: List[List[sp.Symbol]] = []
        self._block_grad_syms: List[List[Tuple[sp.Symbol, ...]]] = []
        self._block_hess_syms: List[List[Tuple[Tuple[sp.Symbol, ...], ...]]] = []
        self._block_val_syms_side: Dict[str, List[List[sp.Symbol]]] = {}
        self._block_grad_syms_side: Dict[str, List[List[Tuple[sp.Symbol, ...]]]] = {}
        self._block_hess_syms_side: Dict[str, List[List[Tuple[Tuple[sp.Symbol, ...], ...]]]] = {}

        for b_idx, blk in enumerate(space.blocks):
            b_vals: List[sp.Symbol] = []
            b_grads: List[Tuple[sp.Symbol, ...]] = []
            b_hesses: List[Tuple[Tuple[sp.Symbol, ...], ...]] = []
            for c in range(blk.value_size):
                vs = sp.Symbol(f"__sb_{prefix}_{self._id}_b{b_idx}_c{c}", real=True)
                gs = tuple(
                    sp.Symbol(f"__sb_g{prefix}_{self._id}_b{b_idx}_c{c}_d{d}", real=True)
                    for d in range(dim)
                )
                h_grid = [[None] * dim for _ in range(dim)]
                for d1 in range(dim):
                    for d2 in range(d1, dim):
                        hs = sp.Symbol(f"__sb_h{prefix}_{self._id}_b{b_idx}_c{c}_d{d1}_{d2}", real=True)
                        h_grid[d1][d2] = h_grid[d2][d1] = hs
                        _SYMBOL_MESH_MAP[hs] = self.mesh
                        _SYMBOL_OWNER_MAP[hs] = self
                hs_tup = tuple(tuple(row) for row in h_grid)

                _SYMBOL_GRAD_MAP[vs] = gs
                _SYMBOL_MESH_MAP[vs] = self.mesh
                _SYMBOL_OWNER_MAP[vs] = self
                for d1, gsym in enumerate(gs):
                    _SYMBOL_GRAD_MAP[gsym] = hs_tup[d1]
                    _SYMBOL_MESH_MAP[gsym] = self.mesh
                    _SYMBOL_OWNER_MAP[gsym] = self
                b_vals.append(vs)
                b_grads.append(gs)
                b_hesses.append(hs_tup)
            self._block_val_syms.append(b_vals)
            self._block_grad_syms.append(b_grads)
            self._block_hess_syms.append(b_hesses)

        # Pre-create paired '+' and '-' symbols for interior facet (dS) restrictions
        for side, tag in (("+", "p"), ("-", "m")):
            s_vals_all: List[List[sp.Symbol]] = []
            s_grads_all: List[List[Tuple[sp.Symbol, ...]]] = []
            s_hesses_all: List[List[Tuple[Tuple[sp.Symbol, ...], ...]]] = []
            for b_idx, blk in enumerate(space.blocks):
                sb_vals: List[sp.Symbol] = []
                sb_grads: List[Tuple[sp.Symbol, ...]] = []
                sb_hesses: List[Tuple[Tuple[sp.Symbol, ...], ...]] = []
                for c in range(blk.value_size):
                    vs_orig = self._block_val_syms[b_idx][c]
                    gs_orig = self._block_grad_syms[b_idx][c]
                    hs_orig = self._block_hess_syms[b_idx][c]
                    vs = sp.Symbol(f"__sb_{prefix}{tag}_{self._id}_b{b_idx}_c{c}", real=True)
                    gs = tuple(
                        sp.Symbol(f"__sb_g{prefix}{tag}_{self._id}_b{b_idx}_c{c}_d{d}", real=True)
                        for d in range(dim)
                    )
                    h_grid = [[None] * dim for _ in range(dim)]
                    for d1 in range(dim):
                        for d2 in range(d1, dim):
                            hs = sp.Symbol(f"__sb_h{prefix}{tag}_{self._id}_b{b_idx}_c{c}_d{d1}_{d2}", real=True)
                            h_grid[d1][d2] = h_grid[d2][d1] = hs
                            _SYMBOL_MESH_MAP[hs] = self.mesh
                            _SYMBOL_OWNER_MAP[hs] = self
                            _SYMBOL_RESTRICT_MAP[(hs_orig[d1][d2], side)] = hs
                    hs_tup = tuple(tuple(row) for row in h_grid)

                    _SYMBOL_GRAD_MAP[vs] = gs
                    _SYMBOL_MESH_MAP[vs] = self.mesh
                    _SYMBOL_OWNER_MAP[vs] = self
                    _SYMBOL_RESTRICT_MAP[(vs_orig, side)] = vs
                    for d_i, (g_orig, gsym) in enumerate(zip(gs_orig, gs)):
                        _SYMBOL_GRAD_MAP[gsym] = hs_tup[d_i]
                        _SYMBOL_MESH_MAP[gsym] = self.mesh
                        _SYMBOL_OWNER_MAP[gsym] = self
                        _SYMBOL_RESTRICT_MAP[(g_orig, side)] = gsym
                    sb_vals.append(vs)
                    sb_grads.append(gs)
                    sb_hesses.append(hs_tup)
                s_vals_all.append(sb_vals)
                s_grads_all.append(sb_grads)
                s_hesses_all.append(sb_hesses)
            self._block_val_syms_side[side] = s_vals_all
            self._block_grad_syms_side[side] = s_grads_all
            self._block_hess_syms_side[side] = s_hesses_all

        if not space.is_mixed:
            self._expr = _as_expr_object(self._block_val_syms[0], space.blocks[0].shape)
        else:
            all_vals = [s for blk_s in self._block_val_syms for s in blk_s]
            self._expr = _DslMatrix(len(all_vals), 1, lambda i, _: all_vals[i])

    def count(self) -> int:
        return self._id

    def as_sympy(self):
        return self._expr

    def __call__(self, side: str):
        """Restrict field to '+' or '-' side of an interior facet (`dS`)."""
        return restrict(self, side)

    def __hash__(self) -> int:
        return hash((type(self).__name__, self._id))

    def __eq__(self, other: object) -> bool:
        return self is other

    # Delegate arithmetic and indexing to underlying SymPy scalar/Matrix expression
    def __getitem__(self, idx):
        return self._expr[idx]

    def __add__(self, other):
        return _to_sympy(self) + _to_sympy(other)

    def __radd__(self, other):
        return _to_sympy(other) + _to_sympy(self)

    def __sub__(self, other):
        return _to_sympy(self) - _to_sympy(other)

    def __rsub__(self, other):
        return _to_sympy(other) - _to_sympy(self)

    def __mul__(self, other):
        if isinstance(other, Measure):
            return other._make_form(self)
        return _to_sympy(self) * _to_sympy(other)

    def __rmul__(self, other):
        return _to_sympy(other) * _to_sympy(self)

    def __truediv__(self, other):
        return _to_sympy(self) / _to_sympy(other)

    def __rtruediv__(self, other):
        return _to_sympy(other) / _to_sympy(self)

    def __pow__(self, other):
        return _to_sympy(self) ** _to_sympy(other)

    def __neg__(self):
        return -_to_sympy(self)


class Coefficient(_FieldBase):
    """Nodal finite-element field (unknown or auxiliary coefficient at current/past step)."""

    def __init__(self, space: Union[FunctionSpace, MixedFunctionSpace], name: Optional[str] = None):
        super().__init__(space, prefix="c", name=name)


class TestFunction(_FieldBase):
    """Variational test function `v`."""

    def __init__(self, space: Union[FunctionSpace, MixedFunctionSpace], name: Optional[str] = None):
        super().__init__(space, prefix="v", name=name)


class TrialFunction(_FieldBase):
    """Variational trial function `du`."""

    def __init__(self, space: Union[FunctionSpace, MixedFunctionSpace], name: Optional[str] = None):
        super().__init__(space, prefix="du", name=name)


class Constant:
    """Element- or step-constant scalar or vector bound from Properties, ProcessInfo, or literal."""

    def __init__(self, mesh: Mesh, shape: Tuple[int, ...] = (), name: Optional[str] = None):
        self._id = _next_id()
        self.mesh = mesh
        self.shape = tuple(int(s) for s in shape)
        self.name = name or f"k{self._id}"
        self.size = 1
        for d in self.shape:
            self.size *= d

        self._syms = [sp.Symbol(f"__sb_k_{self._id}_{i}", real=True) for i in range(self.size)]
        for s in self._syms:
            _SYMBOL_MESH_MAP[s] = mesh
            _SYMBOL_OWNER_MAP[s] = self
        self._expr = _as_expr_object(self._syms, self.shape)

    def count(self) -> int:
        return self._id

    def as_sympy(self):
        return self._expr

    def __hash__(self) -> int:
        return hash(("Constant", self._id))

    def __eq__(self, other: object) -> bool:
        return self is other

    def __getitem__(self, idx):
        return self._expr[idx]

    def __add__(self, other):
        return _to_sympy(self) + _to_sympy(other)

    def __radd__(self, other):
        return _to_sympy(other) + _to_sympy(self)

    def __sub__(self, other):
        return _to_sympy(self) - _to_sympy(other)

    def __rsub__(self, other):
        return _to_sympy(other) - _to_sympy(self)

    def __mul__(self, other):
        if isinstance(other, Measure):
            return other._make_form(self)
        return _to_sympy(self) * _to_sympy(other)

    def __rmul__(self, other):
        return _to_sympy(other) * _to_sympy(self)

    def __truediv__(self, other):
        return _to_sympy(self) / _to_sympy(other)

    def __rtruediv__(self, other):
        return _to_sympy(other) / _to_sympy(self)

    def __pow__(self, other):
        return _to_sympy(self) ** _to_sympy(other)

    def __neg__(self):
        return -_to_sympy(self)


class GaussPointState:
    """Committed per-Gauss-point history variable read from `SandboxElementState::committed_state`.

    Used for Dynamic Subgrid Scales (DSS) and local GP history variables. Pair with
    `SandboxForm(..., gp_state_updates={state_var: updated_expr})` to write trial updates
    into `SandboxElementState::trial_state` (committed automatically on `FinalizeSolutionStep()`).
    """

    def __init__(
        self,
        mesh: Mesh,
        shape: Tuple[int, ...] = (),
        offset: int = 0,
        name: Optional[str] = None,
    ):
        self._id = _next_id()
        self.mesh = mesh
        self.shape = tuple(int(s) for s in shape)
        self.offset = int(offset)
        self.name = name or f"gpstate{self._id}"
        self.size = 1
        for d in self.shape:
            self.size *= d

        self._syms = [sp.Symbol(f"__sb_gps_{self._id}_{i}", real=True) for i in range(self.size)]
        for s in self._syms:
            _SYMBOL_MESH_MAP[s] = mesh
            _SYMBOL_OWNER_MAP[s] = self
        self._expr = _as_expr_object(self._syms, self.shape)

    def count(self) -> int:
        return self._id

    def as_sympy(self):
        return self._expr

    def __hash__(self) -> int:
        return hash(("GaussPointState", self._id))

    def __eq__(self, other: object) -> bool:
        return self is other

    def __getitem__(self, idx):
        return self._expr[idx]

    def __add__(self, other):
        return _to_sympy(self) + _to_sympy(other)

    def __radd__(self, other):
        return _to_sympy(other) + _to_sympy(self)

    def __sub__(self, other):
        return _to_sympy(self) - _to_sympy(other)

    def __rsub__(self, other):
        return _to_sympy(other) - _to_sympy(self)

    def __mul__(self, other):
        if isinstance(other, Measure):
            return other._make_form(self)
        return _to_sympy(self) * _to_sympy(other)

    def __rmul__(self, other):
        return _to_sympy(other) * _to_sympy(self)

    def __truediv__(self, other):
        return _to_sympy(self) / _to_sympy(other)

    def __rtruediv__(self, other):
        return _to_sympy(other) / _to_sympy(self)

    def __pow__(self, other):
        return _to_sympy(self) ** _to_sympy(other)

    def __neg__(self):
        return -_to_sympy(self)


def _to_sympy(obj):
    if isinstance(obj, (_FieldBase, Constant, GaussPointState)):
        return obj.as_sympy()
    if isinstance(obj, complex):
        return sp.Float(obj.real) + sp.I * sp.Float(obj.imag)
    if isinstance(obj, (int, float)):
        return sp.Float(obj) if isinstance(obj, float) else sp.Integer(obj)
    return obj


def _wrap_matrix(m: sp.MatrixBase) -> _DslMatrix:
    if isinstance(m, _DslMatrix):
        return m
    return _DslMatrix(m.rows, m.cols, lambda i, j: m[i, j])


def restrict(expr, side: str):
    """Restrict an expression (field, gradient, FacetNormal, etc.) to '+' or '-' side of `dS`."""
    if side not in ("+", "-"):
        raise ValueError(f"Restriction side must be '+' or '-', got {side!r}.")
    e = _to_sympy(expr)
    if isinstance(e, sp.MatrixBase):
        return _DslMatrix(e.rows, e.cols, lambda i, j: restrict(e[i, j], side))
    if not hasattr(e, "free_symbols"):
        return e
    subs = {}
    for s in e.free_symbols:
        mapped = _SYMBOL_RESTRICT_MAP.get((s, side))
        if mapped is not None:
            subs[s] = mapped
    return e.xreplace(subs) if subs else e


def avg(expr):
    """Interior-facet average: `0.5 * (expr('+') + expr('-'))`."""
    ep = restrict(expr, "+")
    em = restrict(expr, "-")
    res = sp.Rational(1, 2) * (ep + em)
    return _wrap_matrix(res) if isinstance(res, sp.MatrixBase) else res


def jump(a, n=None):
    """UFL-compatible interior-facet jump operator.
      - `jump(v)` = `v('+') - v('-')`
      - `jump(v, n)` for scalar `v` = `v('+') * n('+') + v('-') * n('-')` (vector)
      - `jump(v, n)` for vector `v` = `dot(v('+'), n('+')) + dot(v('-'), n('-'))` (scalar)
    """
    ap = restrict(a, "+")
    am = restrict(a, "-")
    if n is None:
        res = ap - am
        return _wrap_matrix(res) if isinstance(res, sp.MatrixBase) else res
    np_ = restrict(n, "+")
    nm_ = restrict(n, "-")
    if isinstance(ap, sp.MatrixBase) and ap.cols == 1:
        return dot(ap, np_) + dot(am, nm_)
    res = ap * np_ + am * nm_
    return _wrap_matrix(res) if isinstance(res, sp.MatrixBase) else res


def split(field: _FieldBase) -> Tuple[Any, ...]:
    """Split a mixed `Coefficient` / `TestFunction` / `TrialFunction` into sub-field expressions."""
    if not field.space.is_mixed:
        return (field.as_sympy(),)
    return tuple(
        _as_expr_object(val_syms, blk.shape)
        for val_syms, blk in zip(field._block_val_syms, field.space.blocks)
    )


def SpatialCoordinate(mesh: Mesh) -> _DslMatrix:
    """Physical spatial coordinate vector `x` at the quadrature point."""
    return _DslMatrix(mesh.dim, 1, lambda d, _: mesh._x_syms[d])


def FacetNormal(mesh: Mesh) -> _DslMatrix:
    """Outward unit facet normal vector `n` for exterior (`ds`) and interior (`dS`) facet integrals."""
    return _DslMatrix(mesh.dim, 1, lambda d, _: mesh._n_syms[d])


def CellDiameter(mesh: Mesh) -> sp.Symbol:
    """Cell diameter `h` (maximum vertex-to-vertex distance)."""
    return mesh._h_sym


def MetricTensor(mesh: Mesh) -> _DslMatrix:
    """Covariant element metric tensor `G = J^{-T} J^{-1} = iJT * iJT^T` (symmetric dim x dim)."""
    return _DslMatrix(mesh.dim, mesh.dim, lambda i, j: mesh._G_syms[i][j])


def FacetArea(mesh: Mesh) -> sp.Symbol:
    """Physical facet measure (edge length in 2D, face area in 3D) for `ds` and `dS` integrals."""
    return mesh._facet_area_sym


def FacetDiameter(mesh: Mesh) -> sp.Symbol:
    """Maximum vertex-to-vertex distance of the current facet for `ds` and `dS` integrals."""
    return mesh._facet_diam_sym


def Identity(dim: int) -> _DslMatrix:
    return _wrap_matrix(sp.eye(int(dim)))


def as_vector(components: Sequence[Any]) -> _DslMatrix:
    comps = [_to_sympy(c) for c in components]
    return _DslMatrix(len(comps), 1, lambda i, _: comps[i])


def as_matrix(rows: Sequence[Sequence[Any]]) -> _DslMatrix:
    return _DslMatrix([[_to_sympy(x) for x in row] for row in rows])


def _infer_mesh_from_expr(expr) -> Mesh:
    e = _to_sympy(expr)
    syms = _collect_expr_free_symbols(e)
    for s in syms:
        if s in _SYMBOL_MESH_MAP:
            return _SYMBOL_MESH_MAP[s]
    raise ValueError(f"Could not infer dsl.Mesh from expression: {expr!r}")


def _scalar_spatial_deriv(expr: sp.Expr, d: int, mesh: Mesh) -> sp.Expr:
    """Exact spatial derivative d(expr)/dx_d via chain rule over fields & coordinates."""
    res = sp.diff(expr, mesh._x_syms[d])
    for s in expr.free_symbols:
        if s in _SYMBOL_GRAD_MAP:
            res += sp.diff(expr, s) * _SYMBOL_GRAD_MAP[s][d]
    return res


def grad(expr) -> _DslMatrix:
    """Spatial gradient matching UFL convention:
      - scalar -> column vector `(dim, 1)`
      - vector `(m, 1)` -> matrix `(m, dim)` with `grad(u)[i, j] = du_i / dx_j`
    """
    e = _to_sympy(expr)
    mesh = _infer_mesh_from_expr(e)
    dim = mesh.dim
    if isinstance(e, sp.MatrixBase):
        if e.cols == 1:
            return _DslMatrix(e.rows, dim, lambda i, d: _scalar_spatial_deriv(e[i, 0], d, mesh))
        raise ValueError(f"grad() expects a scalar or column vector, got shape {e.shape}.")
    return _DslMatrix(dim, 1, lambda d, _: _scalar_spatial_deriv(e, d, mesh))


def div(expr):
    """Spatial divergence: scalar for vectors, column vector of row divergences for matrices."""
    e = _to_sympy(expr)
    mesh = _infer_mesh_from_expr(e)
    dim = mesh.dim
    if not isinstance(e, sp.MatrixBase):
        raise ValueError("div() requires a vector or matrix expression.")
    if e.cols == 1:
        if e.rows != dim:
            raise ValueError(f"div() vector length {e.rows} != mesh dimension {dim}.")
        return sum(_scalar_spatial_deriv(e[d, 0], d, mesh) for d in range(dim))
    if e.cols == dim:
        return _DslMatrix(
            e.rows, 1, lambda i, _: sum(_scalar_spatial_deriv(e[i, d], d, mesh) for d in range(dim))
        )
    raise ValueError(f"div() matrix column count {e.cols} != mesh dimension {dim}.")


def curl(expr):
    """Spatial curl operator matching UFL convention:
      - 2D vector `(2, 1)` -> scalar `du_1/dx_0 - du_0/dx_1`
      - 2D scalar -> vector `(du/dx_1, -du/dx_0)`
      - 3D vector `(3, 1)` -> vector `(du_2/dx_1 - du_1/dx_2, du_0/dx_2 - du_2/dx_0, du_1/dx_0 - du_0/dx_1)`
    """
    e = _to_sympy(expr)
    mesh = _infer_mesh_from_expr(e)
    dim = mesh.dim
    if isinstance(e, sp.MatrixBase) and e.cols == 1:
        if dim == 2 and e.rows == 2:
            return _scalar_spatial_deriv(e[1, 0], 0, mesh) - _scalar_spatial_deriv(e[0, 0], 1, mesh)
        if dim == 3 and e.rows == 3:
            return _DslMatrix(
                3, 1,
                [
                    _scalar_spatial_deriv(e[2, 0], 1, mesh) - _scalar_spatial_deriv(e[1, 0], 2, mesh),
                    _scalar_spatial_deriv(e[0, 0], 2, mesh) - _scalar_spatial_deriv(e[2, 0], 0, mesh),
                    _scalar_spatial_deriv(e[1, 0], 0, mesh) - _scalar_spatial_deriv(e[0, 0], 1, mesh),
                ],
            )
        raise ValueError(f"curl() unsupported vector shape {e.shape} for dim={dim}.")
    if dim == 2:
        return _DslMatrix(2, 1, [_scalar_spatial_deriv(e, 1, mesh), -_scalar_spatial_deriv(e, 0, mesh)])
    raise ValueError(f"curl() on scalar requires dim=2, got dim={dim}.")


def conj(expr):
    """Complex conjugate of a scalar, vector, or matrix expression."""
    e = _to_sympy(expr)
    if isinstance(e, sp.MatrixBase):
        return _DslMatrix(e.rows, e.cols, lambda i, j: sp.conjugate(e[i, j]))
    return sp.conjugate(e)


def sym(A) -> _DslMatrix:
    M = _to_sympy(A)
    return _wrap_matrix(sp.Rational(1, 2) * (M + M.T))


def skew(A) -> _DslMatrix:
    M = _to_sympy(A)
    return _wrap_matrix(sp.Rational(1, 2) * (M - M.T))


def tr(A) -> sp.Expr:
    return _to_sympy(A).trace()


def det(A) -> sp.Expr:
    return _to_sympy(A).det()


def inv(A) -> _DslMatrix:
    return _wrap_matrix(_to_sympy(A).inv())


def transpose(A) -> _DslMatrix:
    return _wrap_matrix(_to_sympy(A).T)


def inner(a, b) -> sp.Expr:
    """Frobenius / Euclidean (sesquilinear when complex) inner product."""
    ea, eb = _to_sympy(a), _to_sympy(b)
    if isinstance(ea, sp.MatrixBase) and isinstance(eb, sp.MatrixBase):
        if ea.shape != eb.shape:
            raise ValueError(f"inner() shape mismatch: {ea.shape} vs {eb.shape}.")
        return sum(ea[i, j] * sp.conjugate(eb[i, j]) for i in range(ea.rows) for j in range(ea.cols))
    return ea * sp.conjugate(eb)


def dot(a, b):
    """UFL-compatible dot contraction (scalar, vector-vector, matrix-vector, matrix-matrix)."""
    ea, eb = _to_sympy(a), _to_sympy(b)
    if isinstance(ea, sp.MatrixBase) and isinstance(eb, sp.MatrixBase):
        if ea.cols == 1 and eb.cols == 1:
            if ea.rows != eb.rows:
                raise ValueError(f"dot() vector length mismatch: {ea.rows} vs {eb.rows}.")
            return sum(ea[i, 0] * eb[i, 0] for i in range(ea.rows))
        return _wrap_matrix(ea * eb)
    return ea * eb


def outer(a, b) -> _DslMatrix:
    ea, eb = _to_sympy(a), _to_sympy(b)
    return _wrap_matrix(ea * eb.T)


def sqrt(x):
    return sp.sqrt(_to_sympy(x))


def ln(x):
    return sp.log(_to_sympy(x))


def log(x):
    return sp.log(_to_sympy(x))


def exp(x):
    return sp.exp(_to_sympy(x))


def sin(x):
    return sp.sin(_to_sympy(x))


def cos(x):
    return sp.cos(_to_sympy(x))


def tan(x):
    return sp.tan(_to_sympy(x))


def conditional(cond, true_val, false_val):
    """Conditional expression (emits C99 ternary operator)."""
    return sp.Piecewise((_to_sympy(true_val), cond), (_to_sympy(false_val), True))


def hessian(expr):
    """Second-order spatial derivative tensor (Hessian):
      - scalar -> symmetric `(dim, dim)` `_DslMatrix` with `H[i, j] = d^2 expr / (dx_i dx_j)`
      - vector `(m, 1)` -> tuple of `m` symmetric `(dim, dim)` `_DslMatrix` tensors
    """
    e = _to_sympy(expr)
    mesh = _infer_mesh_from_expr(e)
    dim = mesh.dim
    if isinstance(e, sp.MatrixBase) and e.cols == 1:
        return tuple(
            _DslMatrix(
                dim, dim,
                lambda i, j, comp=c: _scalar_spatial_deriv(_scalar_spatial_deriv(e[comp, 0], i, mesh), j, mesh),
            )
            for c in range(e.rows)
        )
    if isinstance(e, sp.MatrixBase):
        raise ValueError(f"hessian() expects a scalar or column vector, got shape {e.shape}.")
    return _DslMatrix(
        dim, dim,
        lambda i, j: _scalar_spatial_deriv(_scalar_spatial_deriv(e, i, mesh), j, mesh),
    )


def laplacian(expr):
    """Spatial Laplacian `div(grad(expr))`: scalar for scalars, `(m, 1)` vector for vectors."""
    e = _to_sympy(expr)
    mesh = _infer_mesh_from_expr(e)
    dim = mesh.dim
    if isinstance(e, sp.MatrixBase) and e.cols == 1:
        return _DslMatrix(
            e.rows, 1,
            lambda c, _: sum(_scalar_spatial_deriv(_scalar_spatial_deriv(e[c, 0], d, mesh), d, mesh) for d in range(dim)),
        )
    if isinstance(e, sp.MatrixBase):
        raise ValueError(f"laplacian() expects a scalar or column vector, got shape {e.shape}.")
    return sum(_scalar_spatial_deriv(_scalar_spatial_deriv(e, d, mesh), d, mesh) for d in range(dim))


class _StopGrad(sp.Function):
    """Differentiation barrier: evaluates to its argument in residuals, zero derivative in tangents."""

    is_real = True

    def _eval_derivative(self, s):
        return sp.S.Zero


def stop_grad(expr):
    """Freeze `expr` during Gateaux / Jacobian differentiation while evaluating it normally at runtime."""
    e = _to_sympy(expr)
    if isinstance(e, sp.MatrixBase):
        return _DslMatrix(e.rows, e.cols, lambda i, j: _StopGrad(e[i, j]))
    if not hasattr(e, "free_symbols") or not e.free_symbols:
        return e
    return _StopGrad(e)


def unwrap_stop_grad(expr):
    """Replace nested `_StopGrad(arg)` with `arg` prior to CSE and C99 code generation."""
    while hasattr(expr, "has") and expr.has(_StopGrad):
        expr = expr.replace(_StopGrad, lambda arg: arg)
    return expr


def smooth_abs(x, eps: float = 1e-12):
    """Smooth differentiable approximation `sqrt(x^2 + eps^2)` to `|x|`."""
    ex = _to_sympy(x)
    ep = _to_sympy(float(eps))
    return sp.sqrt(ex * ex + ep * ep)


def smooth_norm(vec, eps: float = 1e-12):
    """Smooth differentiable Euclidean/Frobenius norm `sqrt(inner(v, v) + eps^2)`."""
    ev = _to_sympy(vec)
    ep = _to_sympy(float(eps))
    if isinstance(ev, sp.MatrixBase):
        sq = sum(ev[i, j] * ev[i, j] for i in range(ev.rows) for j in range(ev.cols))
        return sp.sqrt(sq + ep * ep)
    return sp.sqrt(ev * ev + ep * ep)


def smooth_max(a, b, eps: float = 1e-12):
    """Smooth differentiable approximation to `max(a, b)`."""
    ea, eb = _to_sympy(a), _to_sympy(b)
    return sp.Rational(1, 2) * (ea + eb + smooth_abs(ea - eb, eps=eps))


def smooth_min(a, b, eps: float = 1e-12):
    """Smooth differentiable approximation to `min(a, b)`."""
    ea, eb = _to_sympy(a), _to_sympy(b)
    return sp.Rational(1, 2) * (ea + eb - smooth_abs(ea - eb, eps=eps))


def pos_part(x, eps: float = 1e-12):
    """Smooth positive part `max(x, 0)`."""
    ex = _to_sympy(x)
    return sp.Rational(1, 2) * (ex + smooth_abs(ex, eps=eps))


_STRESS_MEASURE_CODES: Dict[str, int] = {
    "cauchy": 0,
    "pk2": 1,
    "second_piola_kirchhoff": 1,
    "pk1": 2,
    "first_piola_kirchhoff": 2,
    "kirchhoff": 3,
}


@dataclass(frozen=True)
class _ConstitutiveLawCallSpec:
    """Metadata describing a single `dsl.constitutive_law(...)` evaluation point."""

    cl_id: int
    strain_size: int
    stress_measure_code: int
    stress_measure_name: str
    strain_voigt: Tuple[sp.Expr, ...]
    def_grad_flat: Optional[Tuple[sp.Expr, ...]]
    dim: int
    det_f: Optional[sp.Expr]


_CL_CALL_SPECS: Dict[int, _ConstitutiveLawCallSpec] = {}


class _ConstitutiveStressComp(sp.Function):
    """Opaque Voigt stress component backed by a Kratos `ConstitutiveLaw` callback.

    Arguments are `(cl_id_int, comp_a_int, e_0, ..., e_{s-1})`.
    Differentiating w.r.t. strain component `e_b` (`argindex = 3 + b`) returns
    the symbolic algorithmic tangent entry `__sb_cl_{cl_id}_C_{comp_a}_{b}`,
    so `sp.diff` automatically produces exact material, geometric, and coupled
    tangent blocks without hand-written B-matrices.
    """

    is_real = True

    def fdiff(self, argindex=1):
        if argindex <= 2:
            return sp.S.Zero
        cl_id = int(self.args[0])
        comp_a = int(self.args[1])
        comp_b = argindex - 3
        return sp.Symbol(f"__sb_cl_{cl_id}_C_{comp_a}_{comp_b}", real=True)


def _collect_expr_free_symbols(expr) -> set:
    """Collect all free symbols in `expr`, including auxiliary `deformation_gradient` expressions."""
    if not hasattr(expr, "free_symbols"):
        return set()
    syms = set(expr.free_symbols)
    if hasattr(expr, "atoms"):
        seen_ids = set()
        for atom in expr.atoms(_ConstitutiveStressComp):
            cid = int(atom.args[0])
            if cid in seen_ids:
                continue
            seen_ids.add(cid)
            spec = _CL_CALL_SPECS.get(cid)
            if spec is not None:
                if spec.def_grad_flat is not None:
                    for fe in spec.def_grad_flat:
                        if hasattr(fe, "free_symbols"):
                            syms |= fe.free_symbols
                if spec.det_f is not None and hasattr(spec.det_f, "free_symbols"):
                    syms |= spec.det_f.free_symbols
    return syms


def _canonicalize_cl_expr(
    expr: sp.Expr,
    subs: Dict[sp.Symbol, sp.Symbol],
    cl_id_map: Dict[int, int],
    cl_meta_parts: List[str],
) -> sp.Expr:
    """Canonicalize `_ConstitutiveStressComp` IDs and record CL metadata for deterministic cache keys."""
    if not hasattr(expr, "has") or not expr.has(_ConstitutiveStressComp):
        return expr.xreplace(subs) if hasattr(expr, "xreplace") else expr

    def _remap(cl_id_arg, comp_arg, *strain_args):
        orig_id = int(cl_id_arg)
        if orig_id not in cl_id_map:
            new_id = len(cl_id_map)
            cl_id_map[orig_id] = new_id
            spec = _CL_CALL_SPECS.get(orig_id)
            if spec is not None:
                fg_str = (
                    ",".join(sp.srepr(fe.xreplace(subs)) for fe in spec.def_grad_flat)
                    if spec.def_grad_flat is not None
                    else "none"
                )
                cl_meta_parts.append(
                    f"cl{new_id}:m{spec.stress_measure_code}:s{spec.strain_size}:d{spec.dim}:F[{fg_str}]"
                )
        new_id = cl_id_map[orig_id]
        sub_strains = tuple(sa.xreplace(subs) if hasattr(sa, "xreplace") else sa for sa in strain_args)
        return _ConstitutiveStressComp(sp.Integer(new_id), comp_arg, *sub_strains)

    remapped = expr.replace(_ConstitutiveStressComp, _remap)
    return remapped.xreplace(subs)


def constitutive_law(
    strain,
    *,
    deformation_gradient=None,
    stress_measure: str = "Cauchy",
    strain_size: Optional[int] = None,
    voigt_output: bool = False,
) -> _DslMatrix:
    """Evaluate a Kratos `ConstitutiveLaw` attached to `Properties[CONSTITUTIVE_LAW]` at each Gauss point.

    Args:
        strain: Symmetric 2x2 or 3x3 strain tensor (e.g. `dsl.sym(dsl.grad(u))` or Green–Lagrange
            `0.5*(F^T*F - I)`), or an engineering Voigt strain column vector of length 3, 4, or 6.
        deformation_gradient: Optional dim x dim deformation gradient `F` (e.g. `I + dsl.grad(u)`)
            forwarded to `ConstitutiveLaw::Parameters::SetDeformationGradientF` and `SetDeterminantF`
            for finite-strain constitutive laws.
        stress_measure: Stress measure passed to `ConstitutiveLaw::CalculateMaterialResponse`:
            `"Cauchy"` (default), `"PK2"`, `"PK1"`, or `"Kirchhoff"`.
        strain_size: Optional explicit Voigt length (`3`, `4`, or `6`). Inferred automatically from
            `strain` when omitted (`2x2 -> 3`, `3x3 -> 6`, or vector length).
        voigt_output: If `True`, return the Kratos Voigt stress column vector `(strain_size, 1)`
            directly; otherwise (default) reconstruct the symmetric tensor (`2x2` for size 3,
            `3x3` for size 6; for size 4 returns `2x2` if `strain` was `2x2` else `3x3`).

    Returns:
        `_DslMatrix` of symbolic stress components whose derivatives with respect to `strain`
        automatically resolve to the Kratos `ConstitutiveLaw`'s algorithmic tangent matrix `C`.
    """
    sm_key = stress_measure.strip().lower()
    if sm_key not in _STRESS_MEASURE_CODES:
        raise ValueError(
            f"Unsupported stress_measure '{stress_measure}'. "
            f"Expected one of 'Cauchy', 'PK2', 'PK1', 'Kirchhoff'."
        )
    sm_code = _STRESS_MEASURE_CODES[sm_key]

    S = _to_sympy(strain)
    if not isinstance(S, sp.MatrixBase):
        raise ValueError(
            f"dsl.constitutive_law expects a 2x2/3x3 strain matrix or Voigt vector, got {type(strain).__name__}."
        )

    input_was_2x2 = False
    if S.rows == S.cols and S.rows in (2, 3):
        dim_in = S.rows
        input_was_2x2 = (dim_in == 2)
        target_size = (3 if dim_in == 2 else 6) if strain_size is None else int(strain_size)
        v_strain = voigt_strain(S, size=target_size)
        strain_voigt = tuple(v_strain[i, 0] for i in range(target_size))
    elif S.cols == 1 or S.rows == 1:
        flat = [S[i] for i in range(S.rows * S.cols)]
        if len(flat) not in (3, 4, 6):
            raise ValueError(f"Voigt strain vector length must be 3, 4, or 6, got {len(flat)}.")
        target_size = len(flat) if strain_size is None else int(strain_size)
        if target_size != len(flat):
            raise ValueError(f"Explicit strain_size={target_size} mismatches Voigt vector length {len(flat)}.")
        dim_in = 2 if target_size in (3, 4) else 3
        strain_voigt = tuple(flat)
    else:
        raise ValueError(f"Unsupported strain shape {S.shape} for dsl.constitutive_law.")

    def_grad_flat: Optional[Tuple[sp.Expr, ...]] = None
    det_f: Optional[sp.Expr] = None
    dim = dim_in
    if deformation_gradient is not None:
        Fm = _to_sympy(deformation_gradient)
        if not isinstance(Fm, sp.MatrixBase) or Fm.rows != Fm.cols or Fm.rows not in (2, 3):
            raise ValueError(
                f"deformation_gradient must be a 2x2 or 3x3 matrix, got {getattr(Fm, 'shape', type(Fm))}."
            )
        dim = Fm.rows
        def_grad_flat = tuple(Fm[i, j] for i in range(dim) for j in range(dim))
        det_f = Fm.det()

    cl_id = _next_id()
    _CL_CALL_SPECS[cl_id] = _ConstitutiveLawCallSpec(
        cl_id=cl_id,
        strain_size=target_size,
        stress_measure_code=sm_code,
        stress_measure_name=stress_measure,
        strain_voigt=strain_voigt,
        def_grad_flat=def_grad_flat,
        dim=dim,
        det_f=det_f,
    )

    stress_comps = [
        _ConstitutiveStressComp(sp.Integer(cl_id), sp.Integer(a), *strain_voigt)
        for a in range(target_size)
    ]

    if voigt_output:
        return _DslMatrix(target_size, 1, lambda i, _: stress_comps[i])

    if target_size == 3:
        s0, s1, s2 = stress_comps
        return _DslMatrix([[s0, s2], [s2, s1]])
    if target_size == 4:
        s0, s1, s2, s3 = stress_comps
        if input_was_2x2:
            return _DslMatrix([[s0, s3], [s3, s1]])
        return _DslMatrix([[s0, s3, sp.S.Zero], [s3, s1, sp.S.Zero], [sp.S.Zero, sp.S.Zero, s2]])
    # target_size == 6: [s_xx, s_yy, s_zz, s_xy, s_yz, s_xz]
    s0, s1, s2, s3, s4, s5 = stress_comps
    return _DslMatrix([
        [s0, s3, s5],
        [s3, s1, s4],
        [s5, s4, s2],
    ])


@dataclass(frozen=True)
class Integral:
    """Single cell (`dx`), exterior facet (`ds`), or interior facet (`dS`) integral term."""

    integral_type: str  # "cell", "exterior_facet", or "interior_facet"
    subdomain_id: int   # -1 = default
    integrand: sp.Expr
    mesh: Mesh
    metadata: Dict[str, Any] = field(default_factory=dict)


class Form:
    """Variational form composed of one or more cell/facet `Integral` terms."""

    def __init__(self, integrals: Sequence[Integral]):
        self._integrals: Tuple[Integral, ...] = tuple(integrals)
        if not self._integrals:
            raise ValueError("Empty dsl.Form is not allowed.")
        meshes = {itg.mesh.geometry_name for itg in self._integrals}
        if len(meshes) != 1:
            raise ValueError(f"Form mixes multiple geometries: {sorted(meshes)}.")
        self.mesh: Mesh = self._integrals[0].mesh

    def integrals(self) -> Tuple[Integral, ...]:
        return self._integrals

    def coefficients(self) -> List[Coefficient]:
        found: Dict[int, Coefficient] = {}
        for itg in self._integrals:
            for s in _collect_expr_free_symbols(itg.integrand):
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, Coefficient):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def constants(self) -> List[Constant]:
        found: Dict[int, Constant] = {}
        for itg in self._integrals:
            for s in _collect_expr_free_symbols(itg.integrand):
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, Constant):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def gp_states(self) -> List[GaussPointState]:
        found: Dict[int, GaussPointState] = {}
        for itg in self._integrals:
            for s in _collect_expr_free_symbols(itg.integrand):
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, GaussPointState):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def test_functions(self) -> List[TestFunction]:
        found: Dict[int, TestFunction] = {}
        for itg in self._integrals:
            for s in _collect_expr_free_symbols(itg.integrand):
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, TestFunction):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def has_constitutive_law(self) -> bool:
        return any(
            hasattr(itg.integrand, "has") and itg.integrand.has(_ConstitutiveStressComp)
            for itg in self._integrals
        )

    def signature(self) -> str:
        """Deterministic SHA-256 signature independent of Python object memory addresses."""
        coeffs = self.coefficients()
        consts = self.constants()
        states = self.gp_states()
        tests = self.test_functions()
        subs: Dict[sp.Symbol, sp.Symbol] = {}
        dim = self.mesh.dim

        def _canon_field(f_obj: _FieldBase, tag_prefix: str, new_i: int):
            for b_i, (vs_list, gs_list, hs_list) in enumerate(
                zip(f_obj._block_val_syms, f_obj._block_grad_syms, f_obj._block_hess_syms)
            ):
                for ci, vs in enumerate(vs_list):
                    subs[vs] = sp.Symbol(f"{tag_prefix}{new_i}_b{b_i}_c{ci}", real=True)
                for ci, gs in enumerate(gs_list):
                    for d, gsym in enumerate(gs):
                        subs[gsym] = sp.Symbol(f"G{tag_prefix}{new_i}_b{b_i}_c{ci}_d{d}", real=True)
                for ci, hs in enumerate(hs_list):
                    for d1 in range(dim):
                        for d2 in range(d1, dim):
                            subs[hs[d1][d2]] = sp.Symbol(f"H{tag_prefix}{new_i}_b{b_i}_c{ci}_d{d1}_{d2}", real=True)
            for side, stag in (("+", "P"), ("-", "M")):
                for b_i, (vs_list, gs_list, hs_list) in enumerate(
                    zip(
                        f_obj._block_val_syms_side[side],
                        f_obj._block_grad_syms_side[side],
                        f_obj._block_hess_syms_side[side],
                    )
                ):
                    for ci, vs in enumerate(vs_list):
                        subs[vs] = sp.Symbol(f"{tag_prefix}{stag}{new_i}_b{b_i}_c{ci}", real=True)
                    for ci, gs in enumerate(gs_list):
                        for d, gsym in enumerate(gs):
                            subs[gsym] = sp.Symbol(f"G{tag_prefix}{stag}{new_i}_b{b_i}_c{ci}_d{d}", real=True)
                    for ci, hs in enumerate(hs_list):
                        for d1 in range(dim):
                            for d2 in range(d1, dim):
                                subs[hs[d1][d2]] = sp.Symbol(
                                    f"H{tag_prefix}{stag}{new_i}_b{b_i}_c{ci}_d{d1}_{d2}", real=True
                                )

        for new_i, c in enumerate(coeffs):
            _canon_field(c, "C", new_i)
        for new_i, k in enumerate(consts):
            for ci, ks in enumerate(k._syms):
                subs[ks] = sp.Symbol(f"K{new_i}_{ci}", real=True)
        for new_i, st in enumerate(states):
            for ci, ss in enumerate(st._syms):
                subs[ss] = sp.Symbol(f"S{new_i}_off{st.offset}_{ci}", real=True)
        for new_i, t in enumerate(tests):
            _canon_field(t, "V", new_i)

        parts = [f"geom={self.mesh.geometry_name}"]
        for t in tests:
            parts.append(
                "tspace=" + ",".join(f"{b.family}:{b.degree}:{b.shape}" for b in t.space.blocks)
            )
        cl_id_map: Dict[int, int] = {}
        cl_meta_parts: List[str] = []
        for itg in self._integrals:
            canon = sp.srepr(_canonicalize_cl_expr(itg.integrand, subs, cl_id_map, cl_meta_parts))
            parts.append(
                f"{itg.integral_type}:{itg.subdomain_id}:{sorted(itg.metadata.items())}:{canon}"
            )
        if cl_meta_parts:
            parts.append("cl=" + ";".join(cl_meta_parts))
        return hashlib.sha256("|".join(parts).encode("utf-8")).hexdigest()

    def __add__(self, other: "Form") -> "Form":
        if not isinstance(other, Form):
            return NotImplemented
        return Form(self._integrals + other._integrals)

    def __sub__(self, other: "Form") -> "Form":
        if not isinstance(other, Form):
            return NotImplemented
        return self + (-other)

    def __neg__(self) -> "Form":
        return Form([
            Integral(i.integral_type, i.subdomain_id, -i.integrand, i.mesh, dict(i.metadata))
            for i in self._integrals
        ])

    def __rmul__(self, scalar) -> "Form":
        sc = _to_sympy(scalar)
        return Form([
            Integral(i.integral_type, i.subdomain_id, sc * i.integrand, i.mesh, dict(i.metadata))
            for i in self._integrals
        ])


class Measure:
    """Integration measure `dx`, `ds`, or `dS` supporting subdomain tags and quadrature metadata."""

    def __init__(
        self,
        integral_type: str,
        subdomain_id: int = -1,
        metadata: Optional[Dict[str, Any]] = None,
    ):
        self.integral_type = integral_type
        self.subdomain_id = int(subdomain_id)
        self.metadata = dict(metadata or {})

    def __call__(
        self,
        subdomain_id: Optional[int] = None,
        metadata: Optional[Dict[str, Any]] = None,
    ) -> "Measure":
        sid = self.subdomain_id if subdomain_id is None else int(subdomain_id)
        merged = dict(self.metadata)
        if metadata:
            merged.update(metadata)
        return Measure(self.integral_type, sid, merged)

    def _make_form(self, integrand) -> Form:
        expr = _to_sympy(integrand)
        if isinstance(expr, sp.MatrixBase):
            if expr.shape == (1, 1):
                expr = expr[0, 0]
            else:
                raise ValueError(f"Integrand must be a scalar expression, got shape {expr.shape}.")
        mesh = _infer_mesh_from_expr(expr)
        return Form([Integral(self.integral_type, self.subdomain_id, expr, mesh, dict(self.metadata))])

    def __rmul__(self, integrand) -> Form:
        return self._make_form(integrand)


dx = Measure("cell", -1)
ds = Measure("exterior_facet", -1)
dS = Measure("interior_facet", -1)


def derivative(form: Form, coefficient: Coefficient, argument: Union[TestFunction, TrialFunction]) -> Form:
    """Gateaux derivative of a scalar energy functional `Form` w.r.t. `coefficient` in direction `argument`."""
    if not isinstance(form, Form):
        raise TypeError("dsl.derivative() expects a dsl.Form as first argument.")
    if len(coefficient._block_val_syms) != len(argument._block_val_syms):
        raise ValueError("coefficient and argument must belong to matching FunctionSpaces.")

    dim = form.mesh.dim
    new_integrals: List[Integral] = []
    for itg in form.integrals():
        expr = itg.integrand
        free = expr.free_symbols
        d_expr = sp.S.Zero

        def _accum_pairs(c_vblocks, c_gblocks, c_hblocks, a_vblocks, a_gblocks, a_hblocks):
            nonlocal d_expr
            for c_vals, c_grads, c_hesses, a_vals, a_grads, a_hesses in zip(
                c_vblocks, c_gblocks, c_hblocks, a_vblocks, a_gblocks, a_hblocks
            ):
                for cv, av in zip(c_vals, a_vals):
                    if cv in free:
                        d_expr += sp.diff(expr, cv) * av
                for cg_tup, ag_tup in zip(c_grads, a_grads):
                    for cg, ag in zip(cg_tup, ag_tup):
                        if cg in free:
                            d_expr += sp.diff(expr, cg) * ag
                for ch_mat, ah_mat in zip(c_hesses, a_hesses):
                    for d1 in range(dim):
                        for d2 in range(d1, dim):
                            ch = ch_mat[d1][d2]
                            if ch in free:
                                d_expr += sp.diff(expr, ch) * ah_mat[d1][d2]

        _accum_pairs(
            coefficient._block_val_syms,
            coefficient._block_grad_syms,
            coefficient._block_hess_syms,
            argument._block_val_syms,
            argument._block_grad_syms,
            argument._block_hess_syms,
        )
        for side in ("+", "-"):
            _accum_pairs(
                coefficient._block_val_syms_side[side],
                coefficient._block_grad_syms_side[side],
                coefficient._block_hess_syms_side[side],
                argument._block_val_syms_side[side],
                argument._block_grad_syms_side[side],
                argument._block_hess_syms_side[side],
            )

        new_integrals.append(
            Integral(itg.integral_type, itg.subdomain_id, d_expr, itg.mesh, dict(itg.metadata))
        )
    return Form(new_integrals)


def voigt_stress(tensor, size: Optional[int] = None):
    """Convert a symmetric 2x2 or 3x3 stress tensor into Kratos Voigt ordering.

    Matches `MathUtils::StressVectorToTensor` (`kratos/utilities/math_utils.h`):
    - 2D (`size=3`, default): `[s_xx, s_yy, s_xy]`
    - 2D (`size=4`): `[s_xx, s_yy, s_zz, s_xy]` (with `s_zz = 0` for 2x2 input)
    - 3D (`size=6`, default): `[s_xx, s_yy, s_zz, s_xy, s_yz, s_xz]`
    """
    M = _to_sympy(tensor)
    if not isinstance(M, sp.MatrixBase) or M.rows != M.cols or M.rows not in (2, 3):
        raise ValueError(f"voigt_stress expects a 2x2 or 3x3 matrix, got {getattr(M, 'shape', type(M))}.")
    n = M.rows
    target = (3 if n == 2 else 6) if size is None else int(size)
    if target == 3:
        return _DslMatrix([M[0, 0], M[1, 1], M[0, 1]])
    if target == 4:
        szz = M[2, 2] if n == 3 else sp.S.Zero
        return _DslMatrix([M[0, 0], M[1, 1], szz, M[0, 1]])
    if target == 6:
        if n == 2:
            return _DslMatrix([M[0, 0], M[1, 1], sp.S.Zero, M[0, 1], sp.S.Zero, sp.S.Zero])
        return _DslMatrix([M[0, 0], M[1, 1], M[2, 2], M[0, 1], M[1, 2], M[0, 2]])
    raise ValueError(f"Unsupported Voigt stress size {target}; expected 3, 4, or 6.")


def voigt_strain(tensor, size: Optional[int] = None):
    """Convert a symmetric 2x2 or 3x3 strain tensor into Kratos engineering Voigt ordering.

    Off-diagonal shear components are multiplied by 2 (`gamma_ij = 2 * eps_ij`):
    - 2D (`size=3`, default): `[e_xx, e_yy, 2*e_xy]`
    - 2D (`size=4`): `[e_xx, e_yy, e_zz, 2*e_xy]`
    - 3D (`size=6`, default): `[e_xx, e_yy, e_zz, 2*e_xy, 2*e_yz, 2*e_xz]`
    """
    M = _to_sympy(tensor)
    if not isinstance(M, sp.MatrixBase) or M.rows != M.cols or M.rows not in (2, 3):
        raise ValueError(f"voigt_strain expects a 2x2 or 3x3 matrix, got {getattr(M, 'shape', type(M))}.")
    n = M.rows
    target = (3 if n == 2 else 6) if size is None else int(size)
    if target == 3:
        return _DslMatrix([M[0, 0], M[1, 1], 2 * M[0, 1]])
    if target == 4:
        ezz = M[2, 2] if n == 3 else sp.S.Zero
        return _DslMatrix([M[0, 0], M[1, 1], ezz, 2 * M[0, 1]])
    if target == 6:
        if n == 2:
            return _DslMatrix([M[0, 0], M[1, 1], sp.S.Zero, 2 * M[0, 1], sp.S.Zero, sp.S.Zero])
        return _DslMatrix([M[0, 0], M[1, 1], M[2, 2], 2 * M[0, 1], 2 * M[1, 2], 2 * M[0, 2]])
    raise ValueError(f"Unsupported Voigt strain size {target}; expected 3, 4, or 6.")


def von_mises(stress, sigma_zz=None):
    """Compute scalar von Mises equivalent stress from a 2x2/3x3 stress tensor or Voigt stress vector.

    For 2D plane-strain, pass `sigma_zz = nu * (sigma[0, 0] + sigma[1, 1])` (or a 4-component Voigt vector).
    For 2D plane-stress (default when `sigma_zz is None`), assumes `s_zz = 0`.
    """
    S = _to_sympy(stress)
    if not isinstance(S, sp.MatrixBase):
        raise ValueError("von_mises expects a 2x2/3x3 stress tensor or Voigt vector of length 3, 4, or 6.")
    if S.rows == 3 and S.cols == 3:
        sxx, syy, szz = S[0, 0], S[1, 1], S[2, 2]
        sxy, syz, sxz = S[0, 1], S[1, 2], S[0, 2]
    elif S.rows == 2 and S.cols == 2:
        sxx, syy = S[0, 0], S[1, 1]
        szz = _to_sympy(sigma_zz) if sigma_zz is not None else sp.S.Zero
        sxy, syz, sxz = S[0, 1], sp.S.Zero, sp.S.Zero
    elif S.rows * S.cols == 3:
        v = [S[i] for i in range(3)]
        sxx, syy, sxy = v[0], v[1], v[2]
        szz = _to_sympy(sigma_zz) if sigma_zz is not None else sp.S.Zero
        syz, sxz = sp.S.Zero, sp.S.Zero
    elif S.rows * S.cols == 4:
        v = [S[i] for i in range(4)]
        sxx, syy, szz, sxy = v[0], v[1], v[2], v[3]
        syz, sxz = sp.S.Zero, sp.S.Zero
    elif S.rows * S.cols == 6:
        v = [S[i] for i in range(6)]
        sxx, syy, szz, sxy, syz, sxz = v[0], v[1], v[2], v[3], v[4], v[5]
    else:
        raise ValueError(f"Unsupported stress shape {S.shape} for von_mises.")
    j2_3 = sp.Rational(1, 2) * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * (
        sxy ** 2 + syz ** 2 + sxz ** 2
    )
    return sp.sqrt(sp.Max(sp.S.Zero, j2_3))

