# Beam-to-Beam and Beam-to-Solid-Surface Contact

## Overview

`ContactStructuralMechanicsApplication` provides 3D frictionless penalty contact for:
1. **Beam-to-beam contact** (including self-contact), using the force-level All-Angle Beam Contact (ABC) blend between bilateral point-to-point and unilateral Gauss-point-to-segment (GPTS) line contact, plus optional endpoint contact.
2. **Beam-to-solid-surface contact**, using GPTS closest-point projection between beam centrelines and 3D solid boundary facets (`Triangle3D3` and `Quadrilateral3D4`).

It is designed for 3D 2-node Timoshenko beam elements (`LinearTimoshenkoBeamElement3D2N` and `NonLinearTimoshenkoBeamElement3D2N` in `StructuralMechanicsApplication`) and works with both static and implicit dynamic (Newmark / Bossak) solvers. Existing surface-to-surface mortar contact behaviour and APIs are untouched.

## Mathematical Formulation

- **Centreline**: linear segment $\mathbf{r}(\xi) = (1 - \xi)\mathbf{x}_A + \xi \mathbf{x}_B$, $\xi \in [0, 1]$, reference length $L_0$, circular cross-section radius $R$ (`BEAM_CONTACT_RADIUS`, falling back to $\sqrt{A/\pi}$ with a warning if omitted).
- **Regularised penalty law ($C^1$)**:
  - $p(g) = \varepsilon(\bar{g}/2 - g)$ for $g \le 0$
  - $p(g) = \varepsilon(\bar{g} - g)^2 / (2\bar{g})$ for $0 < g < \bar{g}$
  - $p(g) = 0$ for $g \ge \bar{g}$
  - Default $\bar{g} = 0.1\,R_{\min}$; $\bar{g} = 0$ selects the plain linear penalty law.
- **All-Angle Blend (ABC, force-level)**:
  - Smooth cosine transition $k_t(\cos\alpha)$ between $\alpha_1$ (default $10^\circ$) and $\alpha_2$ (default $20^\circ$).
  - Line contribution is weighted by $k_t$ and point contribution by $1 - k_t$, with exact analytical linearisation of $k_t$ for quadratic Newton convergence.
  - Note: force-level ABC conserves linear and angular momentum exactly; energy is conserved to time-integration accuracy for `point_only` and `line_only`, while a small residual contact work may appear inside the blend interval $[\alpha_1, \alpha_2]$ (Meier et al., 2017).
- **DOFs**: Frictionless circular-section contact induces no moments; contact conditions carry `DISPLACEMENT` DOFs only.

## Usage (`ProjectParameters.json`)

Add `beam_contact_process` to `processes` (for example under `list_other_processes`):

```json
{
    "python_module": "beam_contact_process",
    "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
    "Parameters": {
        "model_part_name": "Structure",
        "beam_model_part_names": ["Beams"],
        "solid_surface_model_part_names": [],
        "beam_to_beam": {
            "active": true,
            "formulation": "abc",
            "penalty_line": 1.0e8,
            "penalty_point": 1.0e7,
            "alpha_1_deg": 10.0,
            "alpha_2_deg": 20.0,
            "gauss_points_per_segment": 5,
            "integration_subsegments": 1,
            "endpoint_contact": true,
            "self_contact": true,
            "self_contact_exclusion_length_factor": 4.0,
            "two_half_pass": false
        },
        "beam_to_surface": {
            "active": false,
            "formulation": "gpts_closest_point",
            "penalty": 0.0,
            "gauss_points_per_segment": 5
        },
        "regularization_gap_factor": 0.1,
        "search_margin_factor": 1.0,
        "search_frequency": "step",
        "max_penetration_ratio": 0.1,
        "max_increment_ratio": 0.5,
        "echo_level": 0
    }
}
```

### Parameter Notes
- **Penalties are required** when a contact mode is active: leaving `penalty_line`, `penalty_point`, or `penalty` at `0.0` causes `Check()` to fail with a clear error.
- **Starting penalty guidance**: start with $\varepsilon_\parallel \approx E_{\text{beam}}$ (for line/surface penalty in $\text{N/m}^2$), inspect the penetration-to-radius ratio, and adjust as needed. A warning is logged automatically whenever $\max(-g)/R > \text{max\_penetration\_ratio}$ (default `0.1`).
- **Dynamic analysis**: use `NonLinearTimoshenkoBeamElement3D2N` with `StructuralMechanicsBossakScheme` (`damp_factor_m = 0.0` for undamped Newmark $\gamma = 0.5, \beta = 0.25$).
- **Increment cap**: `BeamContactNewtonRaphsonStrategy` (derived from `ResidualBasedNewtonRaphsonStrategy`) optionally scales the Newton displacement increment uniformly whenever $\max_i \|\Delta \mathbf{u}_i\| > \text{max\_increment\_ratio} \cdot R_{\min}$, preventing beams from jumping through other beams or solid facets.
- **DOF / sparsity rebuild**: ensure the solving strategy has `reform_dofs_at_each_step = true` so the global system matrix rebuilds when `BeamContactPairs` changes.

## Parallelism and MPI Design Notes

- **OpenMP**: Broad-phase spatial search uses `GeometricalObjectsBins` with `IndexPartition::for_each` and thread-local candidate buffers merged deterministically by `(slave_id, master_id)`, guaranteeing bit-identical pair sets independent of thread count.
- **MPI (future work)**: Search and pair creation are structured to be rank-local. Supporting distributed MPI runs will require exchanging a ghost layer of beam segments and solid facets within a halo width of at least $R_{\max} + \text{search\_margin}$ across partition boundaries, and assigning ownership of cross-rank pairs by the slave segment's rank.

## Verification

- **C++ GTests** (`KratosContactStructuralMechanicsCoreTest`):
  - Kinematics projections and penalty law (`test_beam_contact_kinematics.cpp`)
  - Point, line, endpoint, and ABC FD tangents, momentum balance, rigid-body invariance, and angle-sweep continuity (`test_beam_to_beam_contact_condition.cpp`)
  - Parallel search vs brute force, OpenMP thread invariance, self-contact exclusion, and scaling timings (`test_beam_contact_search_process.cpp`)
  - Beam-to-surface `Triangle3D3` and warped `Quadrilateral3D4` FD tangents, sign-loss guard, and multi-facet deduplication (`test_beam_to_surface_contact_condition.cpp`)
- **Python tests**:
  - Solver integration & static/dynamic tests (`tests/test_beam_contact.py`, `small` suite)
  - Verification benchmarks (`tests/test_beam_contact_benchmarks.py`, `nightly` suite): analytic crossing beams, parallel beams line contact, rigid flat surface GPTS patch test (aligned & $17^\circ$-rotated), beam pressed into elastic block, quadratic Newton convergence, 45° dynamic collision energy conservation (point-only, force-level ABC, and potential-level ABC), 7-fiber rope twist, and Steinbrecher et al. (2025) constant-stress mortar tying transfer.

## Advanced Variants (M8 & M9)

- **Coulomb Friction with Contact Moments (M8)**: `BeamToBeamFrictionalContactCondition` implements Zavarise & Wriggers (2000) penalty-regularised Coulomb friction with radial return mapping, surface-offset slip kinematics, contact moments $\mathbf{m} = (-R \mathbf{n}) \times \mathbf{t}_T$ on `ROTATION` DOFs, and exact 24-DOF analytical linearisation.
- **Potential-Based ABC (M9)**: setting `"formulation": "abc_potential"` uses the conservative potential $\Pi_{\text{ABC}} = k_t \Pi_{\text{line}} + (1 - k_t) \Pi_{\text{point}}$, conserving energy even inside the transition interval $[\alpha_1, \alpha_2]$.
- **Hermite $C^1$ Centreline (M9)**: `BeamToBeamHermiteContactCondition` reconstructs $C^1$ cubic Hermite beam centrelines from nodal positions and nodal `ROTATION` triads (Meier et al., 2016/2017).
- **Averaged Surface Normals (M9)**: `BeamToSurfaceContactCondition::SetUseAveragedNormals(true)` evaluates Steinbrecher et al. (2025, eqs. 42–43) interpolated & normalised nodal surface normals.
- **Mortar Penalty Tying (M9)**: `BeamToSurfaceTriangle3D3MortarTyingCondition` and `BeamToSurfaceQuad3D4MortarTyingCondition` assemble dual-basis mortar $D/M$ matrices with $\kappa = 2/L_0$ scaling for exact constant-stress transfer.

## References

- Wriggers, P., Zavarise, G. (1997). *On contact between three-dimensional beams undergoing large deflections.* Commun. Numer. Meth. Eng. 13:429–438.
- Meier, C., Popp, A., Wall, W. A. (2016). *A finite element approach for the line-to-line contact interaction of thin beams with arbitrary orientation.* CMAME 308:377–413.
- Meier, C., Wall, W. A., Popp, A. (2017). *A unified approach for beam-to-beam contact.* CMAME 315:972–1010.
- Steinbrecher, I., Hagmeyer, N., Meier, C., Popp, A. (2025). *A consistent mixed-dimensional coupling approach for 1D Cosserat beams and 2D solid surfaces.* Comput. Mech. 76:1233–1260.
