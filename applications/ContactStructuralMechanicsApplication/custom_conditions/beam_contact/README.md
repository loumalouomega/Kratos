# Beam Contact Conditions

3D frictionless penalty contact conditions for circular-section beams (`LinearTimoshenkoBeamElement3D2N` and `NonLinearTimoshenkoBeamElement3D2N` from `StructuralMechanicsApplication`).

All conditions in this directory carry **translational `DISPLACEMENT` DOFs only** (no `ROTATION` DOFs enter the frictionless formulation) and use fixed-size `BoundedMatrix` / `array_1d` buffers on the `CalculateLocalSystem` hot path to avoid dynamic allocations.

## Conditions

### `BeamToBeamContactCondition` (`beam_to_beam_contact_condition.h/.cpp`)
- **Geometry**: 4 nodes — slave segment $(A, B)$ and master segment $(C, D)$ (12 `DISPLACEMENT` DOFs).
- **Formulations** (selected via condition flags / `BeamContactSearchProcess` JSON):
  - `point_only`: bilateral point-to-point contact at the interior closest point $(\xi, \eta) \in [0, 1]^2$.
  - `line_only`: unilateral Gauss-point-to-segment (GPTS) line contact with $n_{\text{gp}} \in [1, 5]$ Gauss-Legendre points per integration subsegment ($n_{\text{seg}} \ge 1$).
  - `abc` (default): force-level All-Angle Beam Contact blend weighting line contact by $k_t(\cos\alpha)$ and point contact by $1 - k_t(\cos\alpha)$, with exact linearisation of $k_t$ through $\Delta(\cos\alpha)$.
  - Optional unilateral **endpoint contact** for degree-1 beam tip nodes.
  - Optional symmetric **two-half-pass** weighting (`two_half_pass: true`).
- **Tangent**: exact unsymmetric $12 \times 12$ analytical linearisation verified against central finite differences to $< 10^{-6}$ relative error.

### `BeamToSurfaceContactCondition` (`beam_to_surface_contact_condition.h/.cpp`)
- **Registered prototypes**:
  - `BeamToSurfaceTriangle3D3ContactCondition` (2 beam nodes + 3 facet nodes = 15 `DISPLACEMENT` DOFs).
  - `BeamToSurfaceQuad3D4ContactCondition` (2 beam nodes + 4 facet nodes = 18 `DISPLACEMENT` DOFs).
- **Formulation**: GPTS closest-point projection onto faceted 3D solid boundaries (faces, edges, and vertices) with outward-normal orientation and exact analytical linearisation for face, edge, and vertex regimes.
- **Multi-facet deduplication**: `BeamContactSearchProcess` assigns each beam Gauss point exclusively to its unique closest candidate facet via `mActiveGaussPointMask`.
- **Averaged surface normals (M9)**: `SetUseAveragedNormals(true)` / `SetAveragedNodalNormals(...)` implements Steinbrecher et al. (2025, eqs. 42–43) interpolated & normalised nodal normal fields.
- **Sign-loss guard**: raises a clear `KRATOS_ERROR` if a beam centreline crosses to the negative side of a facet ($(\mathbf{r} - \mathbf{x}_s) \cdot \mathbf{n}_{\text{out}} < 0$).

### `BeamToBeamFrictionalContactCondition` (M8, `beam_to_beam_frictional_contact_condition.h/.cpp`)
- **Geometry**: 4 nodes (`[A, B, C, D]`), 24 DOFs (`DISPLACEMENT` + `ROTATION`).
- **Formulation**: Zavarise & Wriggers (2000) penalty-regularised Coulomb friction with radial return mapping (stick/slip), surface-offset slip kinematics, contact moments $\mathbf{m}_1 = (-R_1 \mathbf{n}) \times \mathbf{t}_T$ and $\mathbf{m}_2 = (+R_2 \mathbf{n}) \times (-\mathbf{t}_T)$ on nodal `ROTATION` DOFs, and exact $24 \times 24$ analytical linearisation.

### `BeamToBeamHermiteContactCondition` (M9, `beam_to_beam_hermite_contact_condition.h/.cpp`)
- **Geometry**: 4 nodes (`[A, B, C, D]`), 24 DOFs (`DISPLACEMENT` + `ROTATION`).
- **Formulation**: $C^1$ cubic Hermite centreline reconstructed from nodal positions and nodal tangents $\mathbf{t} = \mathbf{R}(\boldsymbol{\theta})\mathbf{t}_0$ (Rodrigues rotation + exact left Jacobian $\mathbf{T}_L(\boldsymbol{\theta})$), solved via $2 \times 2$ Newton closest-point projection.

### `BeamToSurfaceMortarTyingCondition` (M9, `beam_to_surface_mortar_tying_condition.h/.cpp`)
- **Registered prototypes**: `BeamToSurfaceTriangle3D3MortarTyingCondition` (15 DOFs) and `BeamToSurfaceQuad3D4MortarTyingCondition` (18 DOFs).
- **Formulation**: Steinbrecher et al. (2025) penalty-regularised mortar tying with dual linear basis $\Phi_0(\xi) = 2 - 3\xi$, $\Phi_1(\xi) = 3\xi - 1$ yielding diagonal $D = \text{diag}(L_0/2, L_0/2)$ and $\kappa = 2/L_0$ scaling for exact constant-stress transfer.

## Unit Tests

- `applications/ContactStructuralMechanicsApplication/tests/cpp_tests/conditions/test_beam_to_beam_contact_condition.cpp`
- `applications/ContactStructuralMechanicsApplication/tests/cpp_tests/conditions/test_beam_to_beam_frictional_contact_condition.cpp`
- `applications/ContactStructuralMechanicsApplication/tests/cpp_tests/conditions/test_beam_to_surface_contact_condition.cpp`
- `applications/ContactStructuralMechanicsApplication/tests/cpp_tests/conditions/test_beam_contact_m9_advanced.cpp`
  - Run with: `./KratosContactStructuralMechanicsCoreTest --gtest_filter='*BeamToBeam*:*BeamToSurface*:*BeamContactM9*'`
