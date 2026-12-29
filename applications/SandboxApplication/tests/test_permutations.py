import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.SandboxApplication.geometry_maps import GEOMETRY_SPECS


def _has_basix():
    try:
        import basix  # noqa: F401
        return True
    except ImportError:
        return False


def _make_kratos_reference_geometry(model_part, kratos_name: str, spec):
    """Instantiate a Kratos Geometry on its own reference coordinates."""
    import basix

    ct = getattr(basix.CellType, spec.basix_cell)
    el = basix.create_element(
        basix.ElementFamily.P, ct, spec.degree, basix.LagrangeVariant.equispaced
    )
    bpts = el.points
    # Place Kratos nodes at Basix reference coords (mapped into Kratos node order)
    nodes = []
    for k in range(spec.num_nodes):
        b = spec.kratos_to_basix[k]
        p = bpts[b]
        x = float(p[0])
        y = float(p[1]) if spec.dim >= 2 else 0.0
        z = float(p[2]) if spec.dim >= 3 else 0.0
        nodes.append(model_part.CreateNewNode(k + 1, x, y, z))

    elem = model_part.CreateNewElement(
        spec.kratos_element_name, 1, [n.Id for n in nodes], model_part.GetProperties()[1]
    )
    return elem.GetGeometry(), el


class TestGeometryPermutations(KratosUnittest.TestCase):

    @KratosUnittest.skipUnless(_has_basix(), "fenics-basix not installed")
    def test_all_eight_geometries_coords_shape_functions_and_facets(self):
        import basix

        for kratos_name, spec in GEOMETRY_SPECS.items():
            with self.subTest(geometry=kratos_name):
                # 1. Permutation bijectivity
                b2k = spec.basix_to_kratos
                k2b = spec.kratos_to_basix
                self.assertEqual(len(b2k), spec.num_nodes)
                self.assertEqual(len(k2b), spec.num_nodes)
                for b, k in enumerate(b2k):
                    self.assertEqual(k2b[k], b)

                # 2. Build Kratos geometry and verify PointLocalCoordinates & GlobalCoordinates both ways
                model = KM.Model()
                mp = model.CreateModelPart(f"Perm_{kratos_name}")
                geom, el = _make_kratos_reference_geometry(mp, kratos_name, spec)

                bpts = el.points
                for b in range(spec.num_nodes):
                    k = b2k[b]
                    k_local_arr = (
                        2.0 * bpts[b] - 1.0 if spec.kratos_ref_shift_unit else bpts[b]
                    )
                    local_pt = KM.Array3([
                        float(k_local_arr[0]),
                        float(k_local_arr[1]) if spec.dim >= 2 else 0.0,
                        float(k_local_arr[2]) if spec.dim >= 3 else 0.0,
                    ])

                    # Forward check: GlobalCoordinates(kratos_local) -> node k (Basix ref point b)
                    glob_pt = geom.GlobalCoordinates(local_pt)
                    np.testing.assert_allclose(
                        [glob_pt[d] for d in range(spec.dim)], bpts[b], atol=1e-12
                    )
                    np.testing.assert_allclose(
                        [geom[k].X0, geom[k].Y0, geom[k].Z0][:spec.dim],
                        [glob_pt[d] for d in range(spec.dim)],
                        atol=1e-12,
                    )

                    # Reverse check: on a geometry with node j carrying unique value (j+1, (j+1)^2),
                    # GlobalCoordinates(xi_k) must return (k+1, (k+1)^2), proving N_kratos_j(xi_k) = delta_{jk}.
                    mp_id = model.CreateModelPart(f"PermId_{kratos_name}_{b}")
                    for j in range(spec.num_nodes):
                        mp_id.CreateNewNode(j + 1, float(j + 1), float((j + 1) ** 2), float((j + 1) ** 3))
                    elem_id = mp_id.CreateNewElement(
                        spec.kratos_element_name,
                        1,
                        list(range(1, spec.num_nodes + 1)),
                        mp_id.GetProperties()[1],
                    )
                    id_val = elem_id.GetGeometry().GlobalCoordinates(local_pt)
                    self.assertAlmostEqual(id_val[0], float(k + 1), places=11)
                    self.assertAlmostEqual(id_val[1], float((k + 1) ** 2), places=11)
                    if spec.dim == 3:
                        self.assertAlmostEqual(id_val[2], float((k + 1) ** 3), places=11)

                # 3. Evaluate shape functions at an interior point by comparing
                #    GlobalCoordinates on a non-trivially perturbed geometry:
                #    X_kratos(pt_k) = sum_k N_kratos[k](pt_k) * X[k]
                #    must equal sum_b N_basix[b](pt_b) * X[b2k[b]].
                if spec.dim == 2:
                    pt_b = np.array([[0.23, 0.31]], dtype=float)
                else:
                    pt_b = np.array([[0.19, 0.27, 0.13]], dtype=float)

                if spec.kratos_ref_shift_unit:
                    pt_k = 2.0 * pt_b[0] - 1.0
                else:
                    pt_k = pt_b[0]

                k_pt = KM.Array3([
                    float(pt_k[0]),
                    float(pt_k[1]),
                    float(pt_k[2]) if spec.dim == 3 else 0.0,
                ])
                N_basix = el.tabulate(0, pt_b)[0, 0, :, 0]
                rng = np.random.default_rng(42 + spec.num_nodes)
                # Perturb each node independently and check every basis function N_k(pt_k) == N_basix[k2b[k]](pt_b)
                mp_p = model.CreateModelPart(f"PermPerturb_{kratos_name}")
                X_k = np.zeros((spec.num_nodes, 3), dtype=float)
                for k in range(spec.num_nodes):
                    b = k2b[k]
                    p = bpts[b]
                    pert = rng.uniform(-0.05, 0.05, size=3)
                    X_k[k, :spec.dim] = p + pert[:spec.dim]
                    if spec.dim == 2:
                        X_k[k, 2] = 0.0
                    mp_p.CreateNewNode(k + 1, float(X_k[k, 0]), float(X_k[k, 1]), float(X_k[k, 2]))
                elem_p = mp_p.CreateNewElement(
                    spec.kratos_element_name,
                    1,
                    list(range(1, spec.num_nodes + 1)),
                    mp_p.GetProperties()[1],
                )
                glob_kratos = elem_p.GetGeometry().GlobalCoordinates(k_pt)
                X_b = np.array([X_k[b2k[b]] for b in range(spec.num_nodes)])
                glob_basix = N_basix @ X_b
                np.testing.assert_allclose(
                    [glob_kratos[d] for d in range(spec.dim)],
                    glob_basix[:spec.dim],
                    atol=1e-12,
                )

                # 4. Verify Basix facet vertex tables match Basix sub_entity_connectivity
                ct = getattr(basix.CellType, spec.basix_cell)
                raw_facets = [
                    f[0] for f in basix.cell.sub_entity_connectivity(ct)[spec.dim - 1]
                ]
                expected_k_facets = tuple(
                    tuple(b2k[v] for v in f) for f in raw_facets
                )
                self.assertEqual(spec.basix_facets_kratos_verts, expected_k_facets)


if __name__ == "__main__":
    KratosUnittest.main()
