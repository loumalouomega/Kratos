# Beam Contact Kinematics Utilities

Pure, header-testable C++ geometry and constitutive helpers for 3D frictionless beam-to-beam and beam-to-solid-surface penalty contact. None of the functions in this directory depend on `ModelPart` or solver state.

## Files

- `beam_contact_kinematics.h` / `beam_contact_kinematics.cpp`:
  - **C¹ regularised penalty law** (`EvaluatePenaltyLaw`):
    - $p(g) = \varepsilon(\bar{g}/2 - g)$ for $g \le 0$
    - $p(g) = \varepsilon(\bar{g} - g)^2 / (2\bar{g})$ for $0 < g < \bar{g}$
    - $p(g) = 0$ for $g \ge \bar{g}$
    - Returns contact force/traction $p(g)$, stiffness $k(g) = -dp/dg$, and potential $\Pi(g) = \int_g^\infty p(\gamma)\,d\gamma$. Setting $\bar{g} = 0$ recovers the unregularised linear penalty law.
  - **Force-level All-Angle Beam Contact (ABC) blend** (`EvaluateABCBlend`):
    - Smooth cosine transition $k_t(z)$ on $z = \cos\alpha \in [\cos\alpha_2, \cos\alpha_1]$ with exact derivative $dk_t/dz$.
  - **Bilateral segment-to-segment closest point** (`ComputeSegmentSegmentClosestPoint`):
    - Solves the $2 \times 2$ orthogonality system for $(\xi, \eta)$ with parallel/degenerate detection $\|\mathbf{a} \times \mathbf{b}\|^2 \le \text{tol}\,\|\mathbf{a}\|^2\|\mathbf{b}\|^2$. Never clamps silently.
  - **Unilateral point-to-segment projection** (`ComputePointSegmentProjection`):
    - Orthogonal projection of a point onto a linear segment returning $\eta_c$, distance, and normal.
  - **Point-to-facet closest point** (`ComputePointTriangleClosestPoint`, `ComputePointQuadClosestPoint`):
    - Exact face/edge/vertex closest-point projection onto `Triangle3D3` (closed form) and possibly warped `Quadrilateral3D4` (damped Newton on the face + exact edge/vertex fallback), returning local coordinates $(\zeta_1, \zeta_2)$, feature type (`Face`, `Edge`, `Vertex`), and active edge/vertex index.

## Unit Tests

- `applications/ContactStructuralMechanicsApplication/tests/cpp_tests/utilities/test_beam_contact_kinematics.cpp`
  - Run with: `./KratosContactStructuralMechanicsCoreTest --gtest_filter='*BeamContactKinematics*'`
