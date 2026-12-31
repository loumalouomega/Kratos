# Frictional laws

A frictional law gives the maximum tangential traction (threshold) of a slave node and its derivatives. The mortar conditions, the active set and the convergence criteria only use the interface of `FrictionalLaw`, as an element uses a `ConstitutiveLaw`, so a new law does not require modifying or regenerating any condition.

| Class | Registered name | Threshold | Parameters |
|---|---|---|---|
| `FrictionalLaw` | – | base class | – |
| `CoulombFrictionalLaw` (default) | `CoulombFrictionalLaw` | $s = -\mu\,p_n$ | `FRICTION_COEFFICIENT` |
| `TrescaFrictionalLaw` | `TrescaFrictionalLaw` | $s = \tau_{max}$ | `TRESCA_FRICTION_THRESHOLD` |
| `CappedCoulombFrictionalLaw` | `CappedCoulombFrictionalLaw` | $s = \min(c - \mu\,p_n,\ \tau_{max})$ | `FRICTION_COEFFICIENT`, `FRICTION_COHESION`, `TRESCA_FRICTION_THRESHOLD` (mandatory) |

$p_n$ is negative in compression, like in the rest of the application.

## Interface

| Method | Meaning |
|---|---|
| `Clone()` | Copy of the law. |
| `CalculateThreshold(Values&)` | Fills `Threshold`, `DThresholdDNormalPressure` and `DThresholdDSlipNorm` from `NormalPressure`, `SlipNorm` and `WeightedSlip`. |
| `IsFrictionless(node, properties, process info)` | `true` if the threshold is always zero. These nodes are always in slip. |
| `FinalizeNodeState(node, Values)` | Called once per active slave node at the end of each step. Does nothing by default. |
| `Check(properties, process info)` | Checks the parameters. |

- The law objects are **shared between nodes and threads**, so they have no state. The history of a law must be stored in the nodes (`FinalizeNodeState`).
- `NormalPressure` and `Threshold` are tractions. In the ALM `NormalPressure` is the augmented pressure $\bar\lambda_n = k\,\lambda_n + \varepsilon\,\tilde{g}_n$ ($k$ = `SCALE_FACTOR`), not the Lagrange multiplier $\lambda_n$, which is scaled by $k$.
- `WeightedSlip` is the *weighted* slip (length × area) of the step, and `SlipNorm` its norm. A law that depends on the slip must consider it.
- The parameters are read with `GetParameter`: node, then properties, then process info. The contact processes store in the nodes the average of the properties of their conditions.

## Selection

By name in the settings of the contact process, with or without the suffix `FrictionalLaw`:

```json
"frictional_law"        : "Coulomb",
"friction_coefficients" : {"0" : 0.3}
```

```json
"frictional_law"    : "Tresca",
"tresca_thresholds" : {"0" : 1.0e6}
```

```json
"frictional_law"        : "CappedCoulomb",
"friction_coefficients" : {"0" : 0.3},
"friction_cohesions"    : {"0" : 1.0e5},
"tresca_thresholds"     : {"0" : 1.0e6}
```

In `CappedCoulomb` the cohesion $c$ is optional (zero by default) and the maximum threshold $\tau_{max}$ is mandatory. The cohesion only acts while there is contact, it does not resist the opening.

Or in the properties of the pair, which have priority: `properties[CSMA.FRICTIONAL_LAW] = CSMA.CreateFrictionalLaw("TrescaFrictionalLaw")`. Two laws cannot meet in one node. The MPC contact only supports Coulomb.

## Adding a law

1. Derive from `FrictionalLaw` and override `Clone`, `CalculateThreshold`, `IsFrictionless`, `Check`, `Info`, and `FinalizeNodeState` if it has history.
2. Register it in `KratosContactStructuralMechanicsApplication::Register()` with `KRATOS_REGISTER_FRICTIONAL_LAW`, and expose it in `custom_python/add_custom_frictional_laws_to_python.cpp`.
3. Add its symbolic definition to [`automatic_differentiation/frictional_laws`](../automatic_differentiation/frictional_laws/generate_frictional_laws.py), which prints the C++ statements and verifies the implementation.

`tests/cpp_tests/frictional_laws/slip_weakening_test_frictional_law.h` is a complete example that depends on the slip and has state.

The theory is in [frictional contact](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Theory/Frictional_Contact.md); the implementation reference is [Frictional laws and MPC constraint](https://kratosmultiphysics.github.io/Kratos/pages/Applications/Contact_Structural_Mechanics_Application/Implementation/Frictional_Laws_And_MPC_Constraint.html) ([source](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Implementation/Frictional_Laws_And_MPC_Constraint.md)).
