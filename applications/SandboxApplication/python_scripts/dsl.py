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

from .geometry_maps import GEOMETRY_SPECS, GeometryMapSpec, get_geometry_spec_for_basix


_COUNTER = itertools.count(0)


def _next_id() -> int:
    return next(_COUNTER)


# Registry mapping pointwise SymPy value symbols -> tuple of spatial gradient SymPy symbols
# so `grad(expr)` can differentiate arbitrary compound expressions via the exact chain rule.
_SYMBOL_GRAD_MAP: Dict[sp.Symbol, Tuple[sp.Symbol, ...]] = {}
_SYMBOL_MESH_MAP: Dict[sp.Symbol, "Mesh"] = {}
_SYMBOL_OWNER_MAP: Dict[sp.Symbol, Any] = {}


class Mesh:
    """Reference mesh domain identifying one of the 8 Kratos cell geometries."""

    def __init__(self, geometry_or_cell: str, degree: Optional[int] = None):
        if geometry_or_cell in GEOMETRY_SPECS:
            self.spec: GeometryMapSpec = GEOMETRY_SPECS[geometry_or_cell]
        elif degree is not None:
            self.spec = get_geometry_spec_for_basix(geometry_or_cell, int(degree))
        else:
            raise ValueError(
                f"Unknown geometry '{geometry_or_cell}'. Pass a Kratos geometry name "
                f"({sorted(GEOMETRY_SPECS.keys())}) or (cell_name, degree)."
            )
        self.geometry_name: str = self.spec.kratos_name
        self.dim: int = self.spec.dim
        self.degree: int = self.spec.degree
        self.num_nodes: int = self.spec.num_nodes

        # Pre-create canonical geometry-level pointwise symbols for this mesh
        self._x_syms = tuple(sp.Symbol(f"__sb_x_{d}", real=True) for d in range(self.dim))
        self._n_syms = tuple(sp.Symbol(f"__sb_n_{d}", real=True) for d in range(self.dim))
        self._h_sym = sp.Symbol("__sb_h", real=True)
        for d, xs in enumerate(self._x_syms):
            _SYMBOL_MESH_MAP[xs] = self
        for ns in self._n_syms:
            _SYMBOL_MESH_MAP[ns] = self
        _SYMBOL_MESH_MAP[self._h_sym] = self

    def __repr__(self) -> str:
        return f"Mesh('{self.geometry_name}')"


@dataclass(frozen=True)
class SubSpaceSpec:
    """Describes one scalar or vector sub-block within a FunctionSpace / MixedFunctionSpace."""

    mesh: Mesh
    family: str
    degree: int
    shape: Tuple[int, ...]
    kratos_nodes: Tuple[int, ...]

    @property
    def value_size(self) -> int:
        sz = 1
        for d in self.shape:
            sz *= int(d)
        return sz

    @property
    def num_nodes(self) -> int:
        return len(self.kratos_nodes)

    @property
    def geometry_name(self) -> str:
        if self.degree == self.mesh.degree:
            return self.mesh.geometry_name
        return get_geometry_spec_for_basix(self.mesh.spec.basix_cell, self.degree).kratos_name


class FunctionSpace:
    """Scalar or vector H1 Lagrange finite-element space on a `dsl.Mesh`."""

    def __init__(
        self,
        mesh: Mesh,
        family: str = "Lagrange",
        degree: Optional[int] = None,
        shape: Tuple[int, ...] = (),
    ):
        deg = mesh.degree if degree is None else int(degree)
        if deg > mesh.degree or deg < 1:
            raise ValueError(
                f"Space degree {deg} must satisfy 1 <= degree <= mesh.degree ({mesh.degree})."
            )
        if deg == mesh.degree:
            kratos_nodes = tuple(range(mesh.num_nodes))
        else:
            # Corner vertices in Kratos P2/Q2 geometries always occupy indices 0..num_vertices-1
            sub_spec = get_geometry_spec_for_basix(mesh.spec.basix_cell, deg)
            kratos_nodes = tuple(range(sub_spec.num_nodes))

        self.mesh = mesh
        self.blocks: Tuple[SubSpaceSpec, ...] = (
            SubSpaceSpec(
                mesh=mesh,
                family=family,
                degree=deg,
                shape=tuple(int(s) for s in shape),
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
    """Convert flat list of SymPy symbols into a scalar `sp.Symbol` or `sp.Matrix`."""
    if not shape:
        return syms[0]
    if len(shape) == 1:
        return sp.Matrix(shape[0], 1, lambda i, _: syms[i])
    if len(shape) == 2:
        r, c = shape
        return sp.Matrix(r, c, lambda i, j: syms[i * c + j])
    raise ValueError(f"Unsupported tensor shape {shape}.")


class _FieldBase:
    """Base for `Coefficient`, `TestFunction`, and `TrialFunction` carrying pointwise symbols."""

    def __init__(self, space: Union[FunctionSpace, MixedFunctionSpace], prefix: str, name: Optional[str] = None):
        self._id = _next_id()
        self.space = space
        self.mesh = space.mesh
        self.name = name or f"{prefix}{self._id}"
        dim = self.mesh.dim

        self._block_val_syms: List[List[sp.Symbol]] = []
        self._block_grad_syms: List[List[Tuple[sp.Symbol, ...]]] = []

        flat_idx = 0
        for b_idx, blk in enumerate(space.blocks):
            b_vals: List[sp.Symbol] = []
            b_grads: List[Tuple[sp.Symbol, ...]] = []
            for c in range(blk.value_size):
                vs = sp.Symbol(f"__sb_{prefix}_{self._id}_b{b_idx}_c{c}", real=True)
                gs = tuple(
                    sp.Symbol(f"__sb_g{prefix}_{self._id}_b{b_idx}_c{c}_d{d}", real=True)
                    for d in range(dim)
                )
                _SYMBOL_GRAD_MAP[vs] = gs
                _SYMBOL_MESH_MAP[vs] = self.mesh
                _SYMBOL_OWNER_MAP[vs] = self
                for gsym in gs:
                    _SYMBOL_MESH_MAP[gsym] = self.mesh
                    _SYMBOL_OWNER_MAP[gsym] = self
                b_vals.append(vs)
                b_grads.append(gs)
                flat_idx += 1
            self._block_val_syms.append(b_vals)
            self._block_grad_syms.append(b_grads)

        if not space.is_mixed:
            self._expr = _as_expr_object(self._block_val_syms[0], space.blocks[0].shape)
        else:
            all_vals = [s for blk_s in self._block_val_syms for s in blk_s]
            self._expr = sp.Matrix(len(all_vals), 1, lambda i, _: all_vals[i])

    def count(self) -> int:
        return self._id

    def as_sympy(self):
        return self._expr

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


def _to_sympy(obj):
    if isinstance(obj, (_FieldBase, Constant)):
        return obj.as_sympy()
    if isinstance(obj, (int, float)):
        return sp.Float(obj) if isinstance(obj, float) else sp.Integer(obj)
    return obj


def split(field: _FieldBase) -> Tuple[Any, ...]:
    """Split a mixed `Coefficient` / `TestFunction` / `TrialFunction` into sub-field expressions."""
    if not field.space.is_mixed:
        return (field.as_sympy(),)
    return tuple(
        _as_expr_object(val_syms, blk.shape)
        for val_syms, blk in zip(field._block_val_syms, field.space.blocks)
    )


def SpatialCoordinate(mesh: Mesh) -> sp.Matrix:
    """Physical spatial coordinate vector `x` at the quadrature point."""
    return sp.Matrix(mesh.dim, 1, lambda d, _: mesh._x_syms[d])


def FacetNormal(mesh: Mesh) -> sp.Matrix:
    """Outward unit facet normal vector `n` for exterior facet (`ds`) integrals."""
    return sp.Matrix(mesh.dim, 1, lambda d, _: mesh._n_syms[d])


def CellDiameter(mesh: Mesh) -> sp.Symbol:
    """Cell diameter `h` (maximum vertex-to-vertex distance)."""
    return mesh._h_sym


def Identity(dim: int) -> sp.Matrix:
    return sp.eye(int(dim))


def as_vector(components: Sequence[Any]) -> sp.Matrix:
    comps = [_to_sympy(c) for c in components]
    return sp.Matrix(len(comps), 1, lambda i, _: comps[i])


def as_matrix(rows: Sequence[Sequence[Any]]) -> sp.Matrix:
    return sp.Matrix([[_to_sympy(x) for x in row] for row in rows])


def _infer_mesh_from_expr(expr) -> Mesh:
    e = _to_sympy(expr)
    syms = e.free_symbols if hasattr(e, "free_symbols") else set()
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


def grad(expr) -> sp.Matrix:
    """Spatial gradient matching UFL convention:
      - scalar -> column vector `(dim, 1)`
      - vector `(m, 1)` -> matrix `(m, dim)` with `grad(u)[i, j] = du_i / dx_j`
    """
    e = _to_sympy(expr)
    mesh = _infer_mesh_from_expr(e)
    dim = mesh.dim
    if isinstance(e, sp.MatrixBase):
        if e.cols == 1:
            return sp.Matrix(e.rows, dim, lambda i, d: _scalar_spatial_deriv(e[i, 0], d, mesh))
        raise ValueError(f"grad() expects a scalar or column vector, got shape {e.shape}.")
    return sp.Matrix(dim, 1, lambda d, _: _scalar_spatial_deriv(e, d, mesh))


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
        return sp.Matrix(
            e.rows, 1, lambda i, _: sum(_scalar_spatial_deriv(e[i, d], d, mesh) for d in range(dim))
        )
    raise ValueError(f"div() matrix column count {e.cols} != mesh dimension {dim}.")


def sym(A) -> sp.Matrix:
    M = _to_sympy(A)
    return sp.Rational(1, 2) * (M + M.T)


def skew(A) -> sp.Matrix:
    M = _to_sympy(A)
    return sp.Rational(1, 2) * (M - M.T)


def tr(A) -> sp.Expr:
    return _to_sympy(A).trace()


def det(A) -> sp.Expr:
    return _to_sympy(A).det()


def inv(A) -> sp.Matrix:
    return _to_sympy(A).inv()


def transpose(A) -> sp.Matrix:
    return _to_sympy(A).T


def inner(a, b) -> sp.Expr:
    """Frobenius / Euclidean inner product of two scalars, vectors, or matrices."""
    ea, eb = _to_sympy(a), _to_sympy(b)
    if isinstance(ea, sp.MatrixBase) and isinstance(eb, sp.MatrixBase):
        if ea.shape != eb.shape:
            raise ValueError(f"inner() shape mismatch: {ea.shape} vs {eb.shape}.")
        return sum(ea[i, j] * eb[i, j] for i in range(ea.rows) for j in range(ea.cols))
    return ea * eb


def dot(a, b):
    """UFL-compatible dot contraction (scalar, vector-vector, matrix-vector, matrix-matrix)."""
    ea, eb = _to_sympy(a), _to_sympy(b)
    if isinstance(ea, sp.MatrixBase) and isinstance(eb, sp.MatrixBase):
        if ea.cols == 1 and eb.cols == 1:
            if ea.rows != eb.rows:
                raise ValueError(f"dot() vector length mismatch: {ea.rows} vs {eb.rows}.")
            return sum(ea[i, 0] * eb[i, 0] for i in range(ea.rows))
        return ea * eb
    return ea * eb


def outer(a, b) -> sp.Matrix:
    ea, eb = _to_sympy(a), _to_sympy(b)
    return ea * eb.T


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


@dataclass(frozen=True)
class Integral:
    """Single cell (`dx`) or exterior facet (`ds`) integral term."""

    integral_type: str  # "cell" or "exterior_facet"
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
            for s in itg.integrand.free_symbols:
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, Coefficient):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def constants(self) -> List[Constant]:
        found: Dict[int, Constant] = {}
        for itg in self._integrals:
            for s in itg.integrand.free_symbols:
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, Constant):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def test_functions(self) -> List[TestFunction]:
        found: Dict[int, TestFunction] = {}
        for itg in self._integrals:
            for s in itg.integrand.free_symbols:
                owner = _SYMBOL_OWNER_MAP.get(s)
                if isinstance(owner, TestFunction):
                    found[owner.count()] = owner
        return [found[k] for k in sorted(found.keys())]

    def signature(self) -> str:
        """Deterministic SHA-256 signature independent of Python object memory addresses."""
        # Canonicalize coefficient/constant/test symbol IDs in order of appearance
        coeffs = self.coefficients()
        consts = self.constants()
        tests = self.test_functions()
        subs: Dict[sp.Symbol, sp.Symbol] = {}
        for new_i, c in enumerate(coeffs):
            for b_i, (vs_list, gs_list) in enumerate(zip(c._block_val_syms, c._block_grad_syms)):
                for ci, vs in enumerate(vs_list):
                    subs[vs] = sp.Symbol(f"C{new_i}_b{b_i}_c{ci}", real=True)
                for ci, gs in enumerate(gs_list):
                    for d, gsym in enumerate(gs):
                        subs[gsym] = sp.Symbol(f"GC{new_i}_b{b_i}_c{ci}_d{d}", real=True)
        for new_i, k in enumerate(consts):
            for ci, ks in enumerate(k._syms):
                subs[ks] = sp.Symbol(f"K{new_i}_{ci}", real=True)
        for new_i, t in enumerate(tests):
            for b_i, (vs_list, gs_list) in enumerate(zip(t._block_val_syms, t._block_grad_syms)):
                for ci, vs in enumerate(vs_list):
                    subs[vs] = sp.Symbol(f"V{new_i}_b{b_i}_c{ci}", real=True)
                for ci, gs in enumerate(gs_list):
                    for d, gsym in enumerate(gs):
                        subs[gsym] = sp.Symbol(f"GV{new_i}_b{b_i}_c{ci}_d{d}", real=True)

        parts = [f"geom={self.mesh.geometry_name}"]
        for itg in self._integrals:
            canon = sp.srepr(itg.integrand.xreplace(subs))
            parts.append(
                f"{itg.integral_type}:{itg.subdomain_id}:{sorted(itg.metadata.items())}:{canon}"
            )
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
    """Integration measure `dx` or `ds` supporting subdomain tags and quadrature metadata."""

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


def derivative(form: Form, coefficient: Coefficient, argument: Union[TestFunction, TrialFunction]) -> Form:
    """Gateaux derivative of a scalar energy functional `Form` w.r.t. `coefficient` in direction `argument`."""
    if not isinstance(form, Form):
        raise TypeError("dsl.derivative() expects a dsl.Form as first argument.")
    if len(coefficient._block_val_syms) != len(argument._block_val_syms):
        raise ValueError("coefficient and argument must belong to matching FunctionSpaces.")

    new_integrals: List[Integral] = []
    for itg in form.integrals():
        expr = itg.integrand
        d_expr = sp.S.Zero
        for c_vals, c_grads, a_vals, a_grads in zip(
            coefficient._block_val_syms,
            coefficient._block_grad_syms,
            argument._block_val_syms,
            argument._block_grad_syms,
        ):
            for cv, av in zip(c_vals, a_vals):
                if cv in expr.free_symbols:
                    d_expr += sp.diff(expr, cv) * av
            for cg_tup, ag_tup in zip(c_grads, a_grads):
                for cg, ag in zip(cg_tup, ag_tup):
                    if cg in expr.free_symbols:
                        d_expr += sp.diff(expr, cg) * ag
        new_integrals.append(
            Integral(itg.integral_type, itg.subdomain_id, d_expr, itg.mesh, dict(itg.metadata))
        )
    return Form(new_integrals)
