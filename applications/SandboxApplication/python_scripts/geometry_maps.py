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
    dim: int
    num_nodes: int
    num_vertices: int
    kratos_element_name: str
    boundary_geometry_name: str
    kratos_condition_name: str
    kratos_ref_shift_unit: bool  # True if Kratos uses [-1, 1]^d and Basix uses [0, 1]^d
    basix_to_kratos: Tuple[int, ...]
    kratos_to_basix: Tuple[int, ...]
    basix_facets_kratos_verts: Tuple[Tuple[int, ...], ...]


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

BY_BASIX_CELL_DEGREE: Dict[Tuple[str, int], GeometryMapSpec] = {
    (spec.basix_cell, spec.degree): spec for spec in GEOMETRY_SPECS.values()
}


def get_geometry_spec(kratos_name: str) -> GeometryMapSpec:
    if kratos_name not in GEOMETRY_SPECS:
        raise ValueError(
            f"Unsupported Kratos geometry '{kratos_name}'. "
            f"Supported: {sorted(GEOMETRY_SPECS.keys())}"
        )
    return GEOMETRY_SPECS[kratos_name]


def get_geometry_spec_for_basix(basix_cell: str, degree: int) -> GeometryMapSpec:
    key = (basix_cell, int(degree))
    if key not in BY_BASIX_CELL_DEGREE:
        raise ValueError(
            f"Unsupported Basix cell/degree {key}. "
            f"Supported: {sorted(BY_BASIX_CELL_DEGREE.keys())}"
        )
    return BY_BASIX_CELL_DEGREE[key]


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

    n_facet_verts = len(spec.basix_facets_kratos_verts[0])
    linked = 0
    for cond in boundary_sub_model_part.Conditions:
        geom = cond.GetGeometry()
        # Vertex nodes are always the first n_facet_verts nodes in Kratos line/tri/quad geometries.
        key = frozenset(geom[i].Id for i in range(n_facet_verts))
        if key not in facet_lookup:
            raise RuntimeError(
                f"SandboxCondition #{cond.Id} with vertex node IDs {sorted(key)} "
                f"did not match any facet of any {spec.kratos_name} element in "
                f"ModelPart '{model_part.Name}'."
            )
        parent_elem, local_facet_idx = facet_lookup[key]
        Sandbox.set_condition_parent_element(cond, parent_elem, local_facet_idx, subdomain_id)
        linked += 1
    return linked
