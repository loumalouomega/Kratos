"""Convenience solver and structured mesh helpers for SandboxApplication."""

from __future__ import annotations

import KratosMultiphysics as KM


def create_newton_raphson_strategy(
    model_part,
    max_iterations: int = 15,
    rel_tol: float = 1e-10,
    abs_tol: float = 1e-12,
    linear_solver=None,
    compute_reactions: bool = False,
    reform_step_dofs: bool = True,
    move_mesh_flag: bool = False,
    echo_level: int = 0,
    use_batched_builder: bool = False,
    chunk_size: int = 64,
):
    """Create a standard Kratos ResidualBasedNewtonRaphsonStrategy (optionally SIMD-batched)."""
    if linear_solver is None:
        linear_solver = KM.SkylineLUFactorizationSolver()
    if use_batched_builder:
        import KratosMultiphysics.SandboxApplication as Sandbox

        builder_and_solver = Sandbox.SandboxBlockBuilderAndSolver(linear_solver, int(chunk_size))
    else:
        builder_and_solver = KM.ResidualBasedBlockBuilderAndSolver(linear_solver)
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    convergence_criteria = KM.ResidualCriteria(rel_tol, abs_tol)
    convergence_criteria.SetEchoLevel(echo_level)
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(
        model_part,
        scheme,
        convergence_criteria,
        builder_and_solver,
        max_iterations,
        compute_reactions,
        reform_step_dofs,
        move_mesh_flag,
    )
    strategy.SetEchoLevel(echo_level)
    strategy.Initialize()
    strategy.Check()
    return strategy


def create_unit_square_mesh(model_part, nx: int, ny: int, geometry_name: str, element_name: str, properties):
    """Create a structured mesh on [0, 1]^2 for Triangle2D3/2D6 or Quadrilateral2D4/2D9."""
    p2 = geometry_name in ("Triangle2D6", "Quadrilateral2D9")
    step = 2 if p2 else 1
    gnx = nx * step
    gny = ny * step

    grid = {}
    nid = 1
    for j in range(gny + 1):
        y = j / gny
        for i in range(gnx + 1):
            x = i / gnx
            model_part.CreateNewNode(nid, x, y, 0.0)
            grid[(i, j)] = nid
            nid += 1

    eid = 1
    for j in range(ny):
        for i in range(nx):
            i0, j0 = i * step, j * step
            if geometry_name == "Triangle2D3":
                n00, n10, n11, n01 = grid[(i0, j0)], grid[(i0 + 1, j0)], grid[(i0 + 1, j0 + 1)], grid[(i0, j0 + 1)]
                model_part.CreateNewElement(element_name, eid, [n00, n10, n11], properties); eid += 1
                model_part.CreateNewElement(element_name, eid, [n00, n11, n01], properties); eid += 1
            elif geometry_name == "Triangle2D6":
                n00, n20, n22, n02 = grid[(i0, j0)], grid[(i0 + 2, j0)], grid[(i0 + 2, j0 + 2)], grid[(i0, j0 + 2)]
                n10, n21, n11, n12, n01 = (
                    grid[(i0 + 1, j0)], grid[(i0 + 2, j0 + 1)], grid[(i0 + 1, j0 + 1)],
                    grid[(i0 + 1, j0 + 2)], grid[(i0, j0 + 1)],
                )
                # Kratos Triangle2D6: [v0, v1, v2, mid01, mid12, mid20]
                model_part.CreateNewElement(element_name, eid, [n00, n20, n22, n10, n21, n11], properties); eid += 1
                model_part.CreateNewElement(element_name, eid, [n00, n22, n02, n11, n12, n01], properties); eid += 1
            elif geometry_name == "Quadrilateral2D4":
                n00, n10, n11, n01 = grid[(i0, j0)], grid[(i0 + 1, j0)], grid[(i0 + 1, j0 + 1)], grid[(i0, j0 + 1)]
                model_part.CreateNewElement(element_name, eid, [n00, n10, n11, n01], properties); eid += 1
            elif geometry_name == "Quadrilateral2D9":
                # Kratos Quad2D9: [0..3 corners CCW, 4..7 edge mids CCW, 8 center]
                nodes = [
                    grid[(i0, j0)], grid[(i0 + 2, j0)], grid[(i0 + 2, j0 + 2)], grid[(i0, j0 + 2)],
                    grid[(i0 + 1, j0)], grid[(i0 + 2, j0 + 1)], grid[(i0 + 1, j0 + 2)], grid[(i0, j0 + 1)],
                    grid[(i0 + 1, j0 + 1)],
                ]
                model_part.CreateNewElement(element_name, eid, nodes, properties); eid += 1
            else:
                raise ValueError(f"Unsupported 2D geometry '{geometry_name}'.")
    return grid


def create_unit_cube_mesh(model_part, nx: int, ny: int, nz: int, geometry_name: str, element_name: str, properties):
    """Create a structured mesh on [0, 1]^3 for Tetrahedra3D4/3D10 or Hexahedra3D8/3D27."""
    p2 = geometry_name in ("Tetrahedra3D10", "Hexahedra3D27")
    step = 2 if p2 else 1
    gnx, gny, gnz = nx * step, ny * step, nz * step

    grid = {}
    nid = 1
    for k in range(gnz + 1):
        z = k / gnz
        for j in range(gny + 1):
            y = j / gny
            for i in range(gnx + 1):
                x = i / gnx
                model_part.CreateNewNode(nid, x, y, z)
                grid[(i, j, k)] = nid
                nid += 1

    # Kuhn 6-tet decomposition of unit cube (all positive Jacobian!)
    # Vertices of cube: v(a,b,c) for a,b,c in {0,1}
    kuhn_tets = [
        ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 0), (1, 1, 1), (1, 0, 1)),
        ((0, 0, 0), (1, 1, 0), (0, 1, 0), (1, 1, 1)),
        ((0, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 1), (1, 1, 1), (0, 0, 1)),
        ((0, 0, 0), (0, 0, 1), (1, 1, 1), (0, 1, 1)),
    ]

    eid = 1
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                i0, j0, k0 = i * step, j * step, k * step
                if geometry_name == "Tetrahedra3D4":
                    for tet in kuhn_tets:
                        nids = [grid[(i0 + a, j0 + b, k0 + c)] for (a, b, c) in tet]
                        model_part.CreateNewElement(element_name, eid, nids, properties)
                        eid += 1
                elif geometry_name == "Tetrahedra3D10":
                    # Kratos Tet3D10: [v0,v1,v2,v3, m01, m12, m20, m03, m13, m23]
                    for tet in kuhn_tets:
                        pts = [(i0 + 2 * a, j0 + 2 * b, k0 + 2 * c) for (a, b, c) in tet]
                        def mid(p, q):
                            return ((p[0] + q[0]) // 2, (p[1] + q[1]) // 2, (p[2] + q[2]) // 2)
                        nids = [
                            grid[pts[0]], grid[pts[1]], grid[pts[2]], grid[pts[3]],
                            grid[mid(pts[0], pts[1])],
                            grid[mid(pts[1], pts[2])],
                            grid[mid(pts[2], pts[0])],
                            grid[mid(pts[0], pts[3])],
                            grid[mid(pts[1], pts[3])],
                            grid[mid(pts[2], pts[3])],
                        ]
                        model_part.CreateNewElement(element_name, eid, nids, properties)
                        eid += 1
                elif geometry_name == "Hexahedra3D8":
                    # Kratos Hex3D8: z=-1 CCW (0,1,2,3), z=+1 CCW (4,5,6,7)
                    nids = [
                        grid[(i0, j0, k0)], grid[(i0 + 1, j0, k0)],
                        grid[(i0 + 1, j0 + 1, k0)], grid[(i0, j0 + 1, k0)],
                        grid[(i0, j0, k0 + 1)], grid[(i0 + 1, j0, k0 + 1)],
                        grid[(i0 + 1, j0 + 1, k0 + 1)], grid[(i0, j0 + 1, k0 + 1)],
                    ]
                    model_part.CreateNewElement(element_name, eid, nids, properties)
                    eid += 1
                elif geometry_name == "Hexahedra3D27":
                    # Kratos Hex3D27 (verified in hexahedra_3d_27.h:536-650)
                    coords_local = [
                        (0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0),
                        (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2),
                        (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0),
                        (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1),
                        (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2),
                        (1, 1, 0), (1, 0, 1), (2, 1, 1), (1, 2, 1), (0, 1, 1), (1, 1, 2),
                        (1, 1, 1),
                    ]
                    nids = [grid[(i0 + a, j0 + b, k0 + c)] for (a, b, c) in coords_local]
                    model_part.CreateNewElement(element_name, eid, nids, properties)
                    eid += 1
                else:
                    raise ValueError(f"Unsupported 3D geometry '{geometry_name}'.")
    return grid
