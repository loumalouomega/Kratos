"""Verified Kratos <-> Basix node and facet permutation tables.

All tables are derived directly from Kratos `PointsLocalCoordinates()` in
`kratos/geometries/*.h` vs `basix.create_element(ElementFamily.P, ct, deg,
LagrangeVariant.equispaced).points` and cross-checked in `test_permutations.py`.

Convention:
- `basix_to_kratos[b] = k`: Basix local node `b` corresponds to Kratos `geometry[k]`.
- `kratos_to_basix[k] = b`: inverse permutation.
- `basix_facets_kratos_verts[f]`: list of Kratos local vertex indices belonging to
  Basix facet `f` (`entity_local_index = f`).
"""

from dataclasses import dataclass
from typing import Dict, List, Tuple


@dataclass(frozen=True)
class GeometryMapSpec:
    kratos_name: str
    basix_cell: str
    degree: int
    dim: int  # geometric embedding dimension (gdim: 2 or 3)
    num_nodes: int
    num_vertices: int
    kratos_element_name: str
    boundary_geometry_name: str
    kratos_condition_name: str
    kratos_ref_shift_unit: bool  # True if Kratos uses [-1, 1]^d and Basix uses [0, 1]^d
    basix_to_kratos: Tuple[int, ...]
    kratos_to_basix: Tuple[int, ...]
    basix_facets_kratos_verts: Tuple[Tuple[int, ...], ...]
    tdim: int = 0  # topological dimension (defaults to dim when 0)

    @property
    def topological_dim(self) -> int:
        return self.tdim if self.tdim > 0 else self.dim


GEOMETRY_SPECS: Dict[str, GeometryMapSpec] = {
    "Triangle2D3": GeometryMapSpec(
        kratos_name="Triangle2D3",
        basix_cell="triangle",
        degree=1,
        dim=2,
        num_nodes=3,
        num_vertices=3,
        kratos_element_name="SandboxElement2D3N",
        boundary_geometry_name="Line2D2",
        kratos_condition_name="SandboxCondition2D2N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2),
        kratos_to_basix=(0, 1, 2),
        basix_facets_kratos_verts=((1, 2), (0, 2), (0, 1)),
    ),
    "Triangle2D6": GeometryMapSpec(
        kratos_name="Triangle2D6",
        basix_cell="triangle",
        degree=2,
        dim=2,
        num_nodes=6,
        num_vertices=3,
        kratos_element_name="SandboxElement2D6N",
        boundary_geometry_name="Line2D3",
        kratos_condition_name="SandboxCondition2D3N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2, 4, 5, 3),
        kratos_to_basix=(0, 1, 2, 5, 3, 4),
        basix_facets_kratos_verts=((1, 2), (0, 2), (0, 1)),
    ),
    "Tetrahedra3D4": GeometryMapSpec(
        kratos_name="Tetrahedra3D4",
        basix_cell="tetrahedron",
        degree=1,
        dim=3,
        num_nodes=4,
        num_vertices=4,
        kratos_element_name="SandboxElement3D4N",
        boundary_geometry_name="Triangle3D3",
        kratos_condition_name="SandboxCondition3D3N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2, 3),
        kratos_to_basix=(0, 1, 2, 3),
        basix_facets_kratos_verts=((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)),
    ),
    "Tetrahedra3D10": GeometryMapSpec(
        kratos_name="Tetrahedra3D10",
        basix_cell="tetrahedron",
        degree=2,
        dim=3,
        num_nodes=10,
        num_vertices=4,
        kratos_element_name="SandboxElement3D10N",
        boundary_geometry_name="Triangle3D6",
        kratos_condition_name="SandboxCondition3D6N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2, 3, 9, 8, 5, 7, 6, 4),
        kratos_to_basix=(0, 1, 2, 3, 9, 6, 8, 7, 5, 4),
        basix_facets_kratos_verts=((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)),
    ),
    "Quadrilateral2D4": GeometryMapSpec(
        kratos_name="Quadrilateral2D4",
        basix_cell="quadrilateral",
        degree=1,
        dim=2,
        num_nodes=4,
        num_vertices=4,
        kratos_element_name="SandboxElement2D4N",
        boundary_geometry_name="Line2D2",
        kratos_condition_name="SandboxCondition2D2N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 3, 2),
        kratos_to_basix=(0, 1, 3, 2),
        basix_facets_kratos_verts=((0, 1), (0, 3), (1, 2), (3, 2)),
    ),
    "Quadrilateral2D9": GeometryMapSpec(
        kratos_name="Quadrilateral2D9",
        basix_cell="quadrilateral",
        degree=2,
        dim=2,
        num_nodes=9,
        num_vertices=4,
        kratos_element_name="SandboxElement2D9N",
        boundary_geometry_name="Line2D3",
        kratos_condition_name="SandboxCondition2D3N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 3, 2, 4, 7, 5, 6, 8),
        kratos_to_basix=(0, 1, 3, 2, 4, 6, 7, 5, 8),
        basix_facets_kratos_verts=((0, 1), (0, 3), (1, 2), (3, 2)),
    ),
    "Hexahedra3D8": GeometryMapSpec(
        kratos_name="Hexahedra3D8",
        basix_cell="hexahedron",
        degree=1,
        dim=3,
        num_nodes=8,
        num_vertices=8,
        kratos_element_name="SandboxElement3D8N",
        boundary_geometry_name="Quadrilateral3D4",
        kratos_condition_name="SandboxCondition3D4N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 3, 2, 4, 5, 7, 6),
        kratos_to_basix=(0, 1, 3, 2, 4, 5, 7, 6),
        basix_facets_kratos_verts=(
            (0, 1, 3, 2),
            (0, 1, 4, 5),
            (0, 3, 4, 7),
            (1, 2, 5, 6),
            (3, 2, 7, 6),
            (4, 5, 7, 6),
        ),
    ),
    "Hexahedra3D27": GeometryMapSpec(
        kratos_name="Hexahedra3D27",
        basix_cell="hexahedron",
        degree=2,
        dim=3,
        num_nodes=27,
        num_vertices=8,
        kratos_element_name="SandboxElement3D27N",
        boundary_geometry_name="Quadrilateral3D9",
        kratos_condition_name="SandboxCondition3D9N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(
            0, 1, 3, 2, 4, 5, 7, 6,
            8, 11, 12, 9, 13, 10, 15, 14, 16, 19, 17, 18,
            20, 21, 24, 22, 23, 25, 26,
        ),
        kratos_to_basix=(
            0, 1, 3, 2, 4, 5, 7, 6,
            8, 11, 13, 9, 10, 12, 15, 14, 16, 18, 19, 17,
            20, 21, 23, 24, 22, 25, 26,
        ),
        basix_facets_kratos_verts=(
            (0, 1, 3, 2),
            (0, 1, 4, 5),
            (0, 3, 4, 7),
            (1, 2, 5, 6),
            (3, 2, 7, 6),
            (4, 5, 7, 6),
        ),
    ),
}

EXTENDED_GEOMETRY_SPECS: Dict[str, GeometryMapSpec] = {
    "Line2D2": GeometryMapSpec(
        kratos_name="Line2D2",
        basix_cell="interval",
        degree=1,
        dim=2,
        tdim=1,
        num_nodes=2,
        num_vertices=2,
        kratos_element_name="SandboxElementLine2D2N",
        boundary_geometry_name="Point2D",
        kratos_condition_name="SandboxConditionPoint2D1N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1),
        kratos_to_basix=(0, 1),
        basix_facets_kratos_verts=((0,), (1,)),
    ),
    "Line2D3": GeometryMapSpec(
        kratos_name="Line2D3",
        basix_cell="interval",
        degree=2,
        dim=2,
        tdim=1,
        num_nodes=3,
        num_vertices=2,
        kratos_element_name="SandboxElementLine2D3N",
        boundary_geometry_name="Point2D",
        kratos_condition_name="SandboxConditionPoint2D1N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 2),
        kratos_to_basix=(0, 1, 2),
        basix_facets_kratos_verts=((0,), (1,)),
    ),
    "Line3D2": GeometryMapSpec(
        kratos_name="Line3D2",
        basix_cell="interval",
        degree=1,
        dim=3,
        tdim=1,
        num_nodes=2,
        num_vertices=2,
        kratos_element_name="SandboxElementLine3D2N",
        boundary_geometry_name="Point3D",
        kratos_condition_name="SandboxConditionPoint3D1N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1),
        kratos_to_basix=(0, 1),
        basix_facets_kratos_verts=((0,), (1,)),
    ),
    "Line3D3": GeometryMapSpec(
        kratos_name="Line3D3",
        basix_cell="interval",
        degree=2,
        dim=3,
        tdim=1,
        num_nodes=3,
        num_vertices=2,
        kratos_element_name="SandboxElementLine3D3N",
        boundary_geometry_name="Point3D",
        kratos_condition_name="SandboxConditionPoint3D1N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 2),
        kratos_to_basix=(0, 1, 2),
        basix_facets_kratos_verts=((0,), (1,)),
    ),
    "Prism3D6": GeometryMapSpec(
        kratos_name="Prism3D6",
        basix_cell="prism",
        degree=1,
        dim=3,
        tdim=3,
        num_nodes=6,
        num_vertices=6,
        kratos_element_name="SandboxElementPrism3D6N",
        boundary_geometry_name="Triangle3D3",
        kratos_condition_name="SandboxCondition3D3N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2, 3, 4, 5),
        kratos_to_basix=(0, 1, 2, 3, 4, 5),
        basix_facets_kratos_verts=((0, 1, 2), (3, 4, 5), (0, 1, 3, 4), (1, 2, 4, 5), (2, 0, 5, 3)),
    ),
    "Prism3D15": GeometryMapSpec(
        kratos_name="Prism3D15",
        basix_cell="prism",
        degree=2,
        dim=3,
        tdim=3,
        num_nodes=15,
        num_vertices=6,
        kratos_element_name="SandboxElementPrism3D15N",
        boundary_geometry_name="Triangle3D6",
        kratos_condition_name="SandboxCondition3D6N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=tuple(range(15)),
        kratos_to_basix=tuple(range(15)),
        basix_facets_kratos_verts=((0, 1, 2), (3, 4, 5), (0, 1, 3, 4), (1, 2, 4, 5), (2, 0, 5, 3)),
    ),
    "Pyramid3D5": GeometryMapSpec(
        kratos_name="Pyramid3D5",
        basix_cell="pyramid",
        degree=1,
        dim=3,
        tdim=3,
        num_nodes=5,
        num_vertices=5,
        kratos_element_name="SandboxElementPyramid3D5N",
        boundary_geometry_name="Quadrilateral3D4",
        kratos_condition_name="SandboxCondition3D4N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 2, 3, 4),
        kratos_to_basix=(0, 1, 2, 3, 4),
        basix_facets_kratos_verts=((0, 1, 3, 2), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    ),
    "Pyramid3D13": GeometryMapSpec(
        kratos_name="Pyramid3D13",
        basix_cell="pyramid",
        degree=2,
        dim=3,
        tdim=3,
        num_nodes=13,
        num_vertices=5,
        kratos_element_name="SandboxElementPyramid3D13N",
        boundary_geometry_name="Quadrilateral3D9",
        kratos_condition_name="SandboxCondition3D9N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=tuple(range(13)),
        kratos_to_basix=tuple(range(13)),
        basix_facets_kratos_verts=((0, 1, 3, 2), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    ),
    "Triangle3D3": GeometryMapSpec(
        kratos_name="Triangle3D3",
        basix_cell="triangle",
        degree=1,
        dim=3,
        tdim=2,
        num_nodes=3,
        num_vertices=3,
        kratos_element_name="SandboxElementTriangle3D3N",
        boundary_geometry_name="Line3D2",
        kratos_condition_name="SandboxConditionLine3D2N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2),
        kratos_to_basix=(0, 1, 2),
        basix_facets_kratos_verts=((1, 2), (0, 2), (0, 1)),
    ),
    "Triangle3D6": GeometryMapSpec(
        kratos_name="Triangle3D6",
        basix_cell="triangle",
        degree=2,
        dim=3,
        tdim=2,
        num_nodes=6,
        num_vertices=3,
        kratos_element_name="SandboxElementTriangle3D6N",
        boundary_geometry_name="Line3D3",
        kratos_condition_name="SandboxConditionLine3D3N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=(0, 1, 2, 4, 5, 3),
        kratos_to_basix=(0, 1, 2, 5, 3, 4),
        basix_facets_kratos_verts=((1, 2), (0, 2), (0, 1)),
    ),
    "Quadrilateral3D4": GeometryMapSpec(
        kratos_name="Quadrilateral3D4",
        basix_cell="quadrilateral",
        degree=1,
        dim=3,
        tdim=2,
        num_nodes=4,
        num_vertices=4,
        kratos_element_name="SandboxElementQuad3D4N",
        boundary_geometry_name="Line3D2",
        kratos_condition_name="SandboxConditionLine3D2N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 3, 2),
        kratos_to_basix=(0, 1, 3, 2),
        basix_facets_kratos_verts=((0, 1), (0, 3), (1, 2), (3, 2)),
    ),
    "Quadrilateral3D9": GeometryMapSpec(
        kratos_name="Quadrilateral3D9",
        basix_cell="quadrilateral",
        degree=2,
        dim=3,
        tdim=2,
        num_nodes=9,
        num_vertices=4,
        kratos_element_name="SandboxElementQuad3D9N",
        boundary_geometry_name="Line3D3",
        kratos_condition_name="SandboxConditionLine3D3N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 3, 2, 4, 7, 5, 6, 8),
        kratos_to_basix=(0, 1, 3, 2, 4, 6, 7, 5, 8),
        basix_facets_kratos_verts=((0, 1), (0, 3), (1, 2), (3, 2)),
    ),
    "Line2D4": GeometryMapSpec(
        kratos_name="Line2D4",
        basix_cell="interval",
        degree=3,
        dim=2,
        tdim=1,
        num_nodes=4,
        num_vertices=2,
        kratos_element_name="SandboxElementLine2D4N",
        boundary_geometry_name="Point2D",
        kratos_condition_name="SandboxConditionPoint2D1N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 2, 3),
        kratos_to_basix=(0, 1, 2, 3),
        basix_facets_kratos_verts=((0,), (1,)),
    ),
    "Line2D5": GeometryMapSpec(
        kratos_name="Line2D5",
        basix_cell="interval",
        degree=4,
        dim=2,
        tdim=1,
        num_nodes=5,
        num_vertices=2,
        kratos_element_name="SandboxElementLine2D5N",
        boundary_geometry_name="Point2D",
        kratos_condition_name="SandboxConditionPoint2D1N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=(0, 1, 2, 3, 4),
        kratos_to_basix=(0, 1, 2, 3, 4),
        basix_facets_kratos_verts=((0,), (1,)),
    ),
    "Triangle2D10": GeometryMapSpec(
        kratos_name="Triangle2D10",
        basix_cell="triangle",
        degree=3,
        dim=2,
        tdim=2,
        num_nodes=10,
        num_vertices=3,
        kratos_element_name="SandboxElement2D10N",
        boundary_geometry_name="Line2D4",
        kratos_condition_name="SandboxCondition2D4N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=tuple(range(10)),
        kratos_to_basix=tuple(range(10)),
        basix_facets_kratos_verts=((1, 2), (0, 2), (0, 1)),
    ),
    "Triangle2D15": GeometryMapSpec(
        kratos_name="Triangle2D15",
        basix_cell="triangle",
        degree=4,
        dim=2,
        tdim=2,
        num_nodes=15,
        num_vertices=3,
        kratos_element_name="SandboxElement2D15N",
        boundary_geometry_name="Line2D5",
        kratos_condition_name="SandboxCondition2D5N",
        kratos_ref_shift_unit=False,
        basix_to_kratos=tuple(range(15)),
        kratos_to_basix=tuple(range(15)),
        basix_facets_kratos_verts=((1, 2), (0, 2), (0, 1)),
    ),
    "Quadrilateral2D8": GeometryMapSpec(
        kratos_name="Quadrilateral2D8",
        basix_cell="quadrilateral",
        degree=2,
        dim=2,
        tdim=2,
        num_nodes=8,
        num_vertices=4,
        kratos_element_name="SandboxElement2D8N",
        boundary_geometry_name="Line2D3",
        kratos_condition_name="SandboxCondition2D3N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=tuple(range(8)),
        kratos_to_basix=tuple(range(8)),
        basix_facets_kratos_verts=((0, 1), (0, 3), (1, 2), (3, 2)),
    ),
    "Quadrilateral3D8": GeometryMapSpec(
        kratos_name="Quadrilateral3D8",
        basix_cell="quadrilateral",
        degree=2,
        dim=3,
        tdim=2,
        num_nodes=8,
        num_vertices=4,
        kratos_element_name="SandboxElementQuad3D8N",
        boundary_geometry_name="Line3D3",
        kratos_condition_name="SandboxConditionLine3D3N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=tuple(range(8)),
        kratos_to_basix=tuple(range(8)),
        basix_facets_kratos_verts=((0, 1), (0, 3), (1, 2), (3, 2)),
    ),
    "Hexahedra3D20": GeometryMapSpec(
        kratos_name="Hexahedra3D20",
        basix_cell="hexahedron",
        degree=2,
        dim=3,
        tdim=3,
        num_nodes=20,
        num_vertices=8,
        kratos_element_name="SandboxElement3D20N",
        boundary_geometry_name="Quadrilateral3D8",
        kratos_condition_name="SandboxCondition3D8N",
        kratos_ref_shift_unit=True,
        basix_to_kratos=tuple(range(20)),
        kratos_to_basix=tuple(range(20)),
        basix_facets_kratos_verts=(
            (0, 1, 3, 2),
            (0, 1, 4, 5),
            (0, 3, 4, 7),
            (1, 2, 5, 6),
            (3, 2, 7, 6),
            (4, 5, 7, 6),
        ),
    ),
}

ALL_GEOMETRY_SPECS: Dict[str, GeometryMapSpec] = {
    **GEOMETRY_SPECS,
    **EXTENDED_GEOMETRY_SPECS,
}

# Prefer canonical full Lagrange geometries in GEOMETRY_SPECS over serendipity Q8/H20 for (cell, degree) lookup
BY_BASIX_CELL_DEGREE: Dict[Tuple[str, int], GeometryMapSpec] = {}
for _spec in list(GEOMETRY_SPECS.values()) + list(EXTENDED_GEOMETRY_SPECS.values()):
    if _spec.topological_dim == _spec.dim:
        _key = (_spec.basix_cell, _spec.degree)
        if _key not in BY_BASIX_CELL_DEGREE:
            BY_BASIX_CELL_DEGREE[_key] = _spec


def get_geometry_spec(kratos_name: str) -> GeometryMapSpec:
    if kratos_name not in ALL_GEOMETRY_SPECS:
        raise ValueError(
            f"Unsupported Kratos geometry '{kratos_name}'. "
            f"Supported: {sorted(ALL_GEOMETRY_SPECS.keys())}"
        )
    return ALL_GEOMETRY_SPECS[kratos_name]


def get_geometry_spec_for_basix(basix_cell: str, degree: int) -> GeometryMapSpec:
    key = (basix_cell, int(degree))
    if key not in BY_BASIX_CELL_DEGREE:
        raise ValueError(
            f"Unsupported Basix cell/degree {key}. "
            f"Supported: {sorted(BY_BASIX_CELL_DEGREE.keys())}"
        )
    return BY_BASIX_CELL_DEGREE[key]


def _vertex_coord_key(node, tol: float = 1e-9) -> Tuple[int, int, int]:
    return (
        int(round(node.X0 / tol)),
        int(round(node.Y0 / tol)),
        int(round(node.Z0 / tol)),
    )


def build_facet_lookup(model_part, spec: GeometryMapSpec):
    """Build a map from frozenset(vertex_node_ids) -> (Element, basix_facet_index)."""
    lookup = {}
    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        if len(geom) != spec.num_nodes:
            continue
        for facet_idx, kratos_vert_indices in enumerate(spec.basix_facets_kratos_verts):
            key = frozenset(geom[v].Id for v in kratos_vert_indices)
            lookup[key] = (elem, facet_idx)
    return lookup


def link_boundary_conditions(
    model_part,
    boundary_sub_model_part,
    spec: GeometryMapSpec,
    subdomain_id: int = -1,
    facet_lookup=None,
) -> int:
    """Link all SandboxConditions in `boundary_sub_model_part` to their parent cell and Basix facet."""
    import KratosMultiphysics.SandboxApplication as Sandbox

    if facet_lookup is None:
        facet_lookup = build_facet_lookup(model_part, spec)

    facet_vert_counts = sorted({len(f) for f in spec.basix_facets_kratos_verts}, reverse=True)
    coord_lookup = None
    linked = 0
    for cond in boundary_sub_model_part.Conditions:
        geom = cond.GetGeometry()
        # Vertex nodes are always the first k nodes in Kratos point/line/tri/quad geometries.
        match = None
        last_key = frozenset()
        for k in facet_vert_counts:
            if k <= len(geom):
                key = frozenset(geom[i].Id for i in range(k))
                last_key = key
                match = facet_lookup.get(key)
                if match is not None:
                    break
        if match is None:
            # Fallback to initial-coordinate matching (useful for DG meshes with unshared nodes).
            if coord_lookup is None:
                coord_lookup = {}
                for elem in model_part.Elements:
                    egeom = elem.GetGeometry()
                    if len(egeom) != spec.num_nodes:
                        continue
                    for facet_idx, kratos_vert_indices in enumerate(spec.basix_facets_kratos_verts):
                        ckey = frozenset(_vertex_coord_key(egeom[v]) for v in kratos_vert_indices)
                        coord_lookup[ckey] = (elem, facet_idx)
            for k in facet_vert_counts:
                if k <= len(geom):
                    ckey = frozenset(_vertex_coord_key(geom[i]) for i in range(k))
                    match = coord_lookup.get(ckey)
                    if match is not None:
                        break
        if match is None:
            raise RuntimeError(
                f"SandboxCondition #{cond.Id} with vertex node IDs {sorted(last_key)} "
                f"did not match any facet of any {spec.kratos_name} element in "
                f"ModelPart '{model_part.Name}'."
            )
        parent_elem, local_facet_idx = match
        Sandbox.set_condition_parent_element(cond, parent_elem, local_facet_idx, subdomain_id)
        linked += 1
    return linked


def _compute_facet_quadrature_permutation(
    coords_plus: Tuple[Tuple[int, int, int], ...],
    coords_minus: Tuple[Tuple[int, int, int], ...],
) -> int:
    """Compute Basix quadrature_permutation for cell- relative to cell+ (with perm_plus=0)."""
    n = len(coords_plus)
    if n == 2:
        # 1D interval facet: 0 = same orientation, 1 = reversed
        return 0 if coords_plus[0] == coords_minus[0] else 1
    if n == 3:
        # 2D triangle facet: perm = 2 * rot + reflect (rot in 0..2, reflect in 0..1)
        for rot in range(3):
            rotated = coords_minus[rot:] + coords_minus[:rot]
            if rotated == coords_plus:
                return 2 * rot
            reflected = (rotated[0], rotated[2], rotated[1])
            if reflected == coords_plus:
                return 2 * rot + 1
    if n == 4:
        # 2D quad facet in Basix tensor-product order (0,1,2,3) -> cycle (0,1,3,2)
        cyc = (0, 1, 3, 2)
        for rot in range(4):
            r_idx = [cyc[(cyc.index(i) + rot) % 4] for i in range(4)]
            cand = tuple(coords_minus[idx] for idx in r_idx)
            if cand == coords_plus:
                return 2 * rot
            ref_idx = (r_idx[0], r_idx[2], r_idx[1], r_idx[3])
            cand_ref = tuple(coords_minus[idx] for idx in ref_idx)
            if cand_ref == coords_plus:
                return 2 * rot + 1
    return 0


def link_interior_facet_conditions(
    model_part,
    spec: GeometryMapSpec,
    properties,
    subdomain_id: int = -1,
    tol: float = 1e-9,
) -> int:
    """Create and link paired interior-facet (dS) SandboxConditions for all shared facets.

    Matches facets by initial vertex coordinates so it works identically for both
    continuous (CG) meshes and discontinuous (DG) meshes with duplicated per-cell nodes.
    """
    import KratosMultiphysics.SandboxApplication as Sandbox

    facet_groups: Dict[frozenset, List[Tuple]] = {}
    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        if len(geom) != spec.num_nodes:
            continue
        for facet_idx, kratos_vert_indices in enumerate(spec.basix_facets_kratos_verts):
            ordered_coords = tuple(_vertex_coord_key(geom[v], tol) for v in kratos_vert_indices)
            key = frozenset(ordered_coords)
            facet_groups.setdefault(key, []).append((elem, facet_idx, kratos_vert_indices, ordered_coords))

    n_facet_verts = len(spec.basix_facets_kratos_verts[0])
    cond_name_by_verts = {
        2: "SandboxCondition2D2N",
        3: "SandboxCondition3D3N",
        4: "SandboxCondition3D4N",
    }
    cond_name = cond_name_by_verts[n_facet_verts]

    next_cond_id = 1
    for existing in model_part.Conditions:
        if existing.Id >= next_cond_id:
            next_cond_id = existing.Id + 1

    created = 0
    for entries in facet_groups.values():
        if len(entries) != 2:
            continue
        (elem_p, f_p, verts_p, coords_p), (elem_m, f_m, _verts_m, coords_m) = entries
        perm_m = _compute_facet_quadrature_permutation(coords_p, coords_m)
        geom_p = elem_p.GetGeometry()
        node_ids = [geom_p[v].Id for v in verts_p]
        cond = model_part.CreateNewCondition(cond_name, next_cond_id, node_ids, properties)
        next_cond_id += 1
        Sandbox.set_condition_interior_parents(
            cond, elem_p, f_p, elem_m, f_m, 0, perm_m, subdomain_id
        )
        created += 1
    return created


def apply_edge_dof_orientations(model_part, spec: GeometryMapSpec) -> int:
    """Apply per-element edge orientation signs (+1 / -1) for H(div) RT1 and H(curl) N1curl spaces.

    On a reference triangle, Basix orients each edge e=(v_a, v_b) from v_a to v_b (v_a < v_b).
    Comparing global node IDs (geom[v_a].Id < geom[v_b].Id) assigns a globally consistent
    edge tangent/normal sign across every pair of adjacent triangles.
    """
    import KratosMultiphysics.SandboxApplication as Sandbox

    if spec.basix_cell != "triangle":
        raise NotImplementedError(
            f"Automatic edge DOF orientation is currently implemented for triangular meshes, "
            f"got '{spec.basix_cell}'."
        )

    updated = 0
    for elem in model_part.Elements:
        geom = elem.GetGeometry()
        if len(geom) != spec.num_nodes:
            continue
        signs = [
            1.0 if geom[v_a].Id < geom[v_b].Id else -1.0
            for (v_a, v_b) in spec.basix_facets_kratos_verts
        ]
        Sandbox.set_element_dof_transform(elem, signs, [], 0)
        updated += 1
    return updated
