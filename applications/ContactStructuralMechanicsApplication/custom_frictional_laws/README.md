# Frictional laws

Small class hierarchy that returns the friction threshold used by the frictional mortar conditions.

```
FrictionalLaw                                   frictional_law.h/.cpp
└── FrictionalLawWithDerivative<TDim, TNumNodes, TNormalVariation, TNumNodesMaster>
                                                frictional_law_with_derivative.h/.cpp
    ├── CoulombFrictionalLaw<…>                 coulomb_frictional_law.h/.cpp
    └── TrescaFrictionalLaw<…>                  tresca_frictional_law.h/.cpp
GeneralFrictionalLaw                            general_frictional_law.h/.cpp (also derived from FrictionalLaw)
```

| Method | Meaning |
|---|---|
| `double GetFrictionCoefficient(const Node&, const PairedCondition&, const ProcessInfo&)` | $\mu$ looked up in the properties, then the node, then the process info (`FRICTION_COEFFICIENT`), 0 otherwise. |
| `double GetThresholdValue(...)` | Maximum admissible tangential traction. Coulomb: $-\mu\,\bar\lambda_n$ with $\bar\lambda_n$ read from `AUGMENTED_NORMAL_CONTACT_PRESSURE`; Tresca: the constant `TRESCA_FRICTION_THRESHOLD`. |
| `FrictionalThreshold CalculateThreshold(const FrictionalState&, ...)` | Threshold for a given pressure, slip velocity, temperature and wear, and its derivatives with respect to the pressure and the velocity. It is the one used by the formulations. |
| `double GetDerivativeThresholdValue(..., const DerivativeDataType&, const MortarConditionMatrices&, IndexDerivative, IndexNode)` | Linearisation of the threshold with respect to the displacement and multiplier DoFs (Coulomb uses $\mathbf{D}$, $\mathbf{M}$ and their derivatives; Tresca returns 0). |

Both laws are instantiated for the five geometry pairs (`2D2N`, `3D3N`, `3D4N`, `3D3N4N`, `3D4N3N`) with and without normal variation and exposed to Python as `CoulombFrictionalLaw<suffix>`, `TrescaFrictionalLaw<suffix>` and `FrictionalLaw<suffix>` (suffix `…NV` for normal variation).

## Laws of the contact pairs

Each pair can have its own law, with the setting `frictional_laws` of the contact processes (`frictional_law_factory.py`). The maximum tangential traction of `GeneralFrictionalLaw` is

$g = \min\left(c + \mu(v)\,f_T(T)\,f_w(w)\,p,\; g_{max}\right), \qquad \mu(v) = \mu_k + (\mu_s - \mu_k)\,e^{-v/v_c}$

with the contact pressure $p$, the slip velocity $v$, the temperature $T$ and the integral $w$ of the pressure over the sliding distance. The name selects the parameters that are accepted:

| `name` | Parameters |
|---|---|
| `Coulomb` | `friction_coefficient` |
| `Tresca` | `friction_threshold`: the traction, whatever the pressure |
| `CappedCoulomb` | `friction_coefficient`, `friction_threshold` (the limit) |
| `RateDependentCoulomb` | `static_friction_coefficient`, `kinetic_friction_coefficient`, `critical_velocity` |
| `General` | all the previous ones and `cohesion` |

`temperature_factors` and `wear_factors` are lists of pairs `[value, factor]`, linear between them and constant outside, for all the laws except `Tresca`.

```json
"friction_coefficients" : {"0" : 0.2},
"frictional_laws"       : [
    {"pair" : "1", "name" : "Tresca", "friction_threshold" : 5.0e7},
    {"pair" : "2", "name" : "CappedCoulomb", "friction_coefficient" : 0.3, "friction_threshold" : 8.0e7}
]
```

The law is stored in the properties of the conditions of the pair (`FRICTIONAL_LAW`). In each iteration `FrictionalLawUtilities` evaluates it in the slave nodes and stores the effective coefficient $\mu = g/p$ in the nodal `FRICTION_COEFFICIENT`, which is what the conditions, the active set and the convergence criteria use, so all the formulations see the same law. The dependence of $\mu$ on the pressure and on the slip is added to the tangent in `CompleteLocalLHS`. Pairs without a law use the constant coefficient, as before. A node that belongs to several pairs uses the law of the last one.

The MPC formulation is the exception: its slipping nodes have no friction force at all, so the laws only change its stick/slip check.

Tests: `tests/test_frictional_laws.py`.

The theory of the frictional formulation (Coulomb cone, stick/slip states, thesis §4.3.4) is in [frictional contact](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Theory/Frictional_Contact.md); the implementation reference is [Frictional laws and MPC constraint](https://kratosmultiphysics.github.io/Kratos/pages/Applications/Contact_Structural_Mechanics_Application/Implementation/Frictional_Laws_And_MPC_Constraint.html) ([source](../../../docs/pages/Applications/Contact_Structural_Mechanics_Application/Implementation/Frictional_Laws_And_MPC_Constraint.md)).
