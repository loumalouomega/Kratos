# Frictional laws

A frictional law gives the maximum tangential traction (threshold) of a slave node and its derivatives. The mortar conditions, the active set and the convergence criteria only use the interface of `FrictionalLaw`, as an element uses a `ConstitutiveLaw`, so a new law does not require modifying or regenerating any condition.

| Class | Registered name | Threshold | Parameters |
|---|---|---|---|
| `FrictionalLaw` | – | base class | – |
| `CoulombFrictionalLaw` (default) | `CoulombFrictionalLaw` | $s = -\mu\,p_n$ | `FRICTION_COEFFICIENT` |
| `TrescaFrictionalLaw` | `TrescaFrictionalLaw` | $s = \tau_{max}$ | `TRESCA_FRICTION_THRESHOLD` |
| `CappedCoulombFrictionalLaw` | `CappedCoulombFrictionalLaw` | $s = \min(c - \mu\,p_n,\ \tau_{max})$ | `FRICTION_COEFFICIENT`, `FRICTION_COHESION`, `TRESCA_FRICTION_THRESHOLD` (mandatory) |
| `SmoothCappedCoulombFrictionalLaw` | `SmoothCappedCoulombFrictionalLaw` | $s = \tau_{max}\tanh\left((c - \mu\,p_n)/\tau_{max}\right)$ | the ones of `CappedCoulomb` |
| `PowerLawFrictionalLaw` | `PowerLawFrictionalLaw` | $s = k\,(-p_n)^n$, linear below $p_0$ | $k$ = `FRICTION_POWER_COEFFICIENT`, $n$ = `FRICTION_POWER_EXPONENT`, $p_0$ = `FRICTION_REFERENCE_PRESSURE` |
| `WanheimBayFrictionalLaw` | `WanheimBayFrictionalLaw` | proportional to $p_n$ up to a limit, then exponential up to $m\,k$ | $m$ = `FRICTION_FACTOR`, $k$ = `FRICTION_SHEAR_YIELD_STRESS` |
| `StaticDynamicCoulombFrictionalLaw` | `StaticDynamicCoulombFrictionalLaw` | friction coefficient which decreases with the slip velocity | `STATIC_FRICTION_COEFFICIENT`, `DYNAMIC_FRICTION_COEFFICIENT`, `FRICTION_DECAY_COEFFICIENT` |
| `SlipWeakeningFrictionalLaw` | `SlipWeakeningFrictionalLaw` | friction coefficient which decreases with the accumulated slip | `STATIC_FRICTION_COEFFICIENT`, `DYNAMIC_FRICTION_COEFFICIENT`, `FRICTION_CRITICAL_SLIP` |
| `StribeckFrictionalLaw` | `StribeckFrictionalLaw` | Stribeck effect and viscous friction | `STATIC_FRICTION_COEFFICIENT`, `DYNAMIC_FRICTION_COEFFICIENT`, `STRIBECK_VELOCITY`, `VISCOUS_FRICTION_COEFFICIENT` |
| `RateAndStateFrictionalLaw` | `RateAndStateFrictionalLaw` | regularised Dieterich–Ruina law, with ageing | `FRICTION_COEFFICIENT`, `RATE_STATE_DIRECT_EFFECT`, `RATE_STATE_EVOLUTION_EFFECT`, `REFERENCE_SLIP_VELOCITY`, `FRICTION_CRITICAL_SLIP`, `MINIMUM_SLIP_VELOCITY` |
| `WearCoulombFrictionalLaw` | `WearCoulombFrictionalLaw` | friction coefficient which changes with the frictional work, and wear depth of Archard as output | `FRICTION_COEFFICIENT`, `WORN_FRICTION_COEFFICIENT`, `FRICTION_CRITICAL_WORK`, `ARCHARD_WEAR_COEFFICIENT` |
| `ThermalCoulombFrictionalLaw` | `ThermalCoulombFrictionalLaw` | friction coefficient which decreases with the temperature | `FRICTION_COEFFICIENT`, `FRICTION_REFERENCE_TEMPERATURE`, `FRICTION_LIMIT_TEMPERATURE`, `FRICTION_TEMPERATURE_EXPONENT` |
| `OrthotropicCoulombFrictionalLaw` | `OrthotropicCoulombFrictionalLaw` | ellipse, with the direction of the slip given by other ellipse | `FRICTION_COEFFICIENT`, `FRICTION_COEFFICIENT_2`, `FRICTION_DIRECTION`, `SLIP_POTENTIAL_COEFFICIENT_1`, `SLIP_POTENTIAL_COEFFICIENT_2` |
| `DahlFrictionalLaw` | `DahlFrictionalLaw` | elastic bristles, without stick state | `FRICTION_COEFFICIENT`, `BRISTLE_STIFFNESS` |
| `LuGreFrictionalLaw` | `LuGreFrictionalLaw` | Dahl with Stribeck effect, damping and viscosity | `STATIC_FRICTION_COEFFICIENT`, `DYNAMIC_FRICTION_COEFFICIENT`, `STRIBECK_VELOCITY`, `VISCOUS_FRICTION_COEFFICIENT`, `BRISTLE_STIFFNESS`, `BRISTLE_DAMPING` |
| `TabulatedCoulombFrictionalLaw` | `TabulatedCoulombFrictionalLaw` | friction coefficient given by a table of the pressure and the slip velocity | `FRICTION_COEFFICIENT`, which multiplies the table. The table is part of the law, so it can only be defined with `tribology` |

$p_n$ is negative in compression, like in the rest of the application.

The expressions of `WanheimBayFrictionalLaw` are the usual fit of the slip line solution of T. Wanheim and N. Bay, *A model for friction in metal forming processes*, CIRP Annals 27(1), 189–194, 1978. The original paper was not available when they were implemented: they have only been checked against the limits of the solution (threshold $m\,k$ for high pressures, limit of proportionality about 1.5 times the yield stress for $m = 1$).

## Interface

| Method | Meaning |
|---|---|
| `Clone()` | Copy of the law. |
| `CalculateThreshold(Values&)` | Fills `Threshold`, `DThresholdDNormalPressure` and `DThresholdDSlipNorm` from `NormalPressure`, `SlipNorm` and `WeightedSlip`. |
| `CalculateTraction(Values&)` | Fills `Traction` and its derivatives with respect to `NormalPressure`, `WeightedSlip`, `TrialTraction` and `Normal`. By default, the threshold in the direction of the trial traction. Only the laws which are not isotropic must override it. |
| `HasStickState()` | `false` if the active nodes are always in slip, with the traction given by the law. |
| `IsFrictionless(node, properties, process info)` | `true` if the threshold is always zero. These nodes are always in slip. |
| `FinalizeNodeState(node, Values)` | Called once per active slave node at the end of each step. Does nothing by default. |
| `Check(properties, process info)` | Checks the parameters. |
| `GetParameterVariables()` | The variables of the parameters. The contact processes transfer them from the properties to the nodes, and accept their names in `frictional_law_parameters`. |

- The law objects are **shared between nodes and threads**, so they have no state. The history of a law must be stored in the nodes (`FinalizeNodeState`).
- `NormalPressure` and `Threshold` are tractions. In the ALM `NormalPressure` is the augmented pressure $\bar\lambda_n = k\,\lambda_n + \varepsilon\,\tilde{g}_n$ ($k$ = `SCALE_FACTOR`), not the Lagrange multiplier $\lambda_n$, which is scaled by $k$.
- `WeightedSlip` is the *weighted* slip (length × area) of the step, and `SlipNorm` its norm. The slip as a length is `SlipNorm/Weight`, and the velocity `SlipNorm/(Weight * GetTimeStep(...))`.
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

The parameters of any law can also be given by the name of their variables, which is the only way in the laws without specific settings. A name which is not a parameter of the law is an error:

```json
"frictional_law"            : "PowerLaw",
"frictional_law_parameters" : {"0" : {"FRICTION_POWER_COEFFICIENT" : 2.0, "FRICTION_POWER_EXPONENT" : 0.8, "FRICTION_REFERENCE_PRESSURE" : 1.0e3}}
```

In `CappedCoulomb` the cohesion $c$ is optional (zero by default) and the maximum threshold $\tau_{max}$ is mandatory. The cohesion only acts while there is contact, it does not resist the opening.

Or in the properties of the pair, which have priority: `properties[CSMA.FRICTIONAL_LAW] = CSMA.CreateFrictionalLaw("TrescaFrictionalLaw")`. The friction can also be defined for each pair of materials, with values which change in time and space (`tribology`, see [Friction between materials](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Theory/Friction_Between_Materials.md)).

Two laws cannot meet in one node. The MPC contact only supports Coulomb.

## Accuracy of the laws which are not proportional to the pressure

The law is evaluated in each condition, with the pressure of the condition. If a slave node is paired with several master faces, their pressures are different and only the sum is meaningful, so the result of a law which is not proportional to the pressure is approximate:

- ALM: the difference comes from the penalty term of the augmented pressure, and vanishes with the penalty. In the 3D patch of `tests/test_frictional_laws.py` it is 0.3% with the automatic penalty and below 0.01% with a penalty 10 times lower.
- Penalty: it cannot be avoided. In the same patch the force is up to 13% lower than the one of the mean pressure.

There is no difference if each slave node is paired with only one master face, nor in Coulomb and Tresca.

## Adding a law

1. Derive from `FrictionalLaw` and override `Clone`, `CalculateThreshold`, `IsFrictionless`, `GetParameterVariables`, `Check`, `Info`, and `FinalizeNodeState` if it has history.
2. Register it in `KratosContactStructuralMechanicsApplication::Register()` with `KRATOS_REGISTER_FRICTIONAL_LAW`, and expose it in `custom_python/add_custom_frictional_laws_to_python.cpp`.
3. Add its symbolic definition to [`automatic_differentiation/frictional_laws`](../automatic_differentiation/frictional_laws/generate_frictional_laws.py), which prints the C++ statements and verifies the implementation.

`tests/cpp_tests/frictional_laws/slip_weakening_test_frictional_law.h` is a complete example that depends on the slip and has state.

The formulas, sources, one example of settings per law and the limitations are in the [catalogue of frictional laws](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Theory/Frictional_Laws.md). The theory is in [frictional contact](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Theory/Frictional_Contact.md); the implementation reference is [Frictional laws and MPC constraint](https://kratosmultiphysics.github.io/Kratos/pages/Applications/Contact_Structural_Mechanics_Application/Implementation/Frictional_Laws_And_MPC_Constraint.html) ([source](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Implementation/Frictional_Laws_And_MPC_Constraint.md)).
