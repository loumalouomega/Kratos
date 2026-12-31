---
title: Catalogue of Frictional Laws
keywords: contact, friction, frictional law, Coulomb, Tresca, Orowan, Wanheim, Bay, Stribeck, slip weakening, rate and state, wear, Archard, thermal, Kratos
tags: [contact, theory, friction, ContactStructuralMechanicsApplication]
sidebar: contact_structural_mechanics_application
summary: Formulas, parameters, sources, settings and limitations of the frictional laws that can be selected by name in the contact processes.
---

This page describes all the laws of `custom_frictional_laws/`. How they are used by the conditions and the active set is explained in [Frictional laws and MPC constraint](../Implementation/Frictional_Laws_And_MPC_Constraint.html), and the frictional formulation in [Frictional contact](Frictional_Contact.html).

Here $$p > 0$$ is the pressure in compression (the code keeps it negative), $$v$$ the slip velocity, $$s$$ the threshold (maximum tangential traction) and $$\mathbf{t}$$ the tangential traction. All the laws work with the ALM and penalty formulations, in 2D and 3D. The MPC contact only supports Coulomb.

## Selection

The law is selected by name, and its parameters are given with the names of their variables. A name which is not a parameter of the law, or a missing mandatory parameter, is an error. The parameters can also be defined in the properties, which have priority.

```json
"contact_type"              : "Frictional",
"frictional_law"            : "SlipWeakening",
"frictional_law_parameters" : {"0" : {"STATIC_FRICTION_COEFFICIENT" : 0.6, "DYNAMIC_FRICTION_COEFFICIENT" : 0.4, "FRICTION_CRITICAL_SLIP" : 1.0e-3}}
```

The key `"0"` is the contact pair. `friction_coefficients`, `tresca_thresholds` and `friction_cohesions` are equivalent to `FRICTION_COEFFICIENT`, `TRESCA_FRICTION_THRESHOLD` and `FRICTION_COHESION`.

## Laws which depend on the pressure

| Law | Threshold | `frictional_law_parameters` of a pair |
|---|---|---|
| `Coulomb` | $$s = \mu p$$ | `{"FRICTION_COEFFICIENT" : 0.3}` |
| `Tresca` | $$s = \tau_{max}$$ | `{"TRESCA_FRICTION_THRESHOLD" : 1.0e6}` |
| `CappedCoulomb` | $$s = \min(c + \mu p, \tau_{max})$$ | `{"FRICTION_COEFFICIENT" : 0.3, "FRICTION_COHESION" : 1.0e5, "TRESCA_FRICTION_THRESHOLD" : 1.0e6}` |
| `SmoothCappedCoulomb` | $$s = \tau_{max}\tanh\left((c + \mu p)/\tau_{max}\right)$$ | the same |
| `PowerLaw` | $$s = k\,p^n$$, and $$s = k\,p_0^{n-1}\,p$$ if $$p < p_0$$ | `{"FRICTION_POWER_COEFFICIENT" : 2.0, "FRICTION_POWER_EXPONENT" : 0.8, "FRICTION_REFERENCE_PRESSURE" : 1.0e3}` |
| `WanheimBay` | see below | `{"FRICTION_FACTOR" : 0.4, "FRICTION_SHEAR_YIELD_STRESS" : 1.0e8}` |

- `CappedCoulomb` without cohesion is the Coulomb–Orowan law of metal forming. The cohesion only acts while there is contact: it is not an adhesion, and does not resist the opening.
- `PowerLaw` needs the reference pressure $$p_0$$ because the derivative of $$p^n$$ is infinite without pressure if $$n < 1$$.
- `WanheimBay`, with $$m$$ = `FRICTION_FACTOR` and $$k$$ = `FRICTION_SHEAR_YIELD_STRESS`, is proportional up to the limit $$(p', s')$$ and then tends to $$m\,k$$ as the real contact area grows to the apparent one:

<p align="center">$$s = \begin{cases} \dfrac{s'}{p'}\,p & p \le p' \\ s' + (m\,k - s')\left(1 - \exp\left(\dfrac{(p' - p)\,s'}{(m\,k - s')\,p'}\right)\right) & p > p' \end{cases}$$</p>

<p align="center">$$p' = k\,\dfrac{1 + \pi/2 + \arccos m + \sqrt{1 - m^2}}{1 + \sqrt{1 - m}}, \qquad s' = k\left(1 - \sqrt{1 - m}\right)$$</p>

## Laws which depend on the slip, the velocity, the history or the temperature

| Law | Threshold | `frictional_law_parameters` of a pair |
|---|---|---|
| `StaticDynamicCoulomb` | $$\mu = \mu_d + (\mu_s - \mu_d)\,e^{-\alpha v}$$ | `{"STATIC_FRICTION_COEFFICIENT" : 0.4, "DYNAMIC_FRICTION_COEFFICIENT" : 0.2, "FRICTION_DECAY_COEFFICIENT" : 10.0}` |
| `SlipWeakening` | $$\mu = \mu_d + (\mu_s - \mu_d)\,e^{-\gamma/D_c}$$, with $$\gamma$$ the accumulated slip | `{"STATIC_FRICTION_COEFFICIENT" : 0.6, "DYNAMIC_FRICTION_COEFFICIENT" : 0.4, "FRICTION_CRITICAL_SLIP" : 1.0e-3}` |
| `Stribeck` | $$\mu = \mu_d + (\mu_s - \mu_d)\,e^{-(v/v_s)^2} + k_v\,v$$ | `{"STATIC_FRICTION_COEFFICIENT" : 0.15, "DYNAMIC_FRICTION_COEFFICIENT" : 0.05, "STRIBECK_VELOCITY" : 0.1, "VISCOUS_FRICTION_COEFFICIENT" : 0.01}` |
| `RateAndState` | see below | `{"FRICTION_COEFFICIENT" : 0.6, "RATE_STATE_DIRECT_EFFECT" : 0.01, "RATE_STATE_EVOLUTION_EFFECT" : 0.015, "REFERENCE_SLIP_VELOCITY" : 1.0e-6, "FRICTION_CRITICAL_SLIP" : 1.0e-5, "MINIMUM_SLIP_VELOCITY" : 1.0e-12}` |
| `WearCoulomb` | $$\mu = \mu_w + (\mu_0 - \mu_w)\,e^{-W/W_c}$$, with $$W$$ the frictional work by unit of area of the previous steps | `{"FRICTION_COEFFICIENT" : 0.1, "WORN_FRICTION_COEFFICIENT" : 0.3, "FRICTION_CRITICAL_WORK" : 1.0e4, "ARCHARD_WEAR_COEFFICIENT" : 1.0e-14}` |
| `ThermalCoulomb` | $$\mu = \mu_0\left(1 - \left(\dfrac{T - T_0}{T_l - T_0}\right)^n\right)$$ between $$T_0$$ and $$T_l$$ | `{"FRICTION_COEFFICIENT" : 0.3, "FRICTION_REFERENCE_TEMPERATURE" : 293.0, "FRICTION_LIMIT_TEMPERATURE" : 1500.0, "FRICTION_TEMPERATURE_EXPONENT" : 1.0}` |

`RateAndState` is the regularised Dieterich–Ruina law with the ageing law, integrated with backward Euler:

<p align="center">$$\mu = a\,\operatorname{asinh}\left(\dfrac{v}{2 v_0}\exp\left(\dfrac{\mu_0 + b\ln(v_0\,\theta/L)}{a}\right)\right), \qquad \dot\theta = 1 - \dfrac{v\,\theta}{L}$$</p>

In steady state $$\mu \approx \mu_0 + (a - b)\ln(v/v_0)$$. `MINIMUM_SLIP_VELOCITY` is added to $$v$$, so it is never zero. It gives the threshold of the stick state. If it is too small there is almost no friction at rest, any tangential force causes creep, and the convergence is difficult when the surfaces do not slide. The initial state is $$L/v_0$$.

The slip (length) is the weighted slip of the node divided by the row sum of the mortar operator $$\mathbf{D}$$ of the previous step, and the velocity is the slip divided by `DELTA_TIME`, which must be positive. The states are stored in the nodes once per converged step, as non-historical variables that can be printed: `ACCUMULATED_SLIP`, `RATE_STATE_VARIABLE`, `FRICTIONAL_WORK` and `WEAR_DEPTH`. The last one is the depth of Archard, $$h = \int k\,p\,v\,dt$$, and **it does not modify the geometry**.

## Limitations

- **Several solutions.** The laws whose friction decreases (`StaticDynamicCoulomb`, `SlipWeakening`, `Stribeck`, `RateAndState`) can have several solutions or jumps between them. Small steps may be needed.
- **Time step.** The slip velocity is the mean one of the step. In a quasi-static analysis the result of the laws which depend on the velocity depends on the time given to the load.
- **History.** `WearCoulomb` uses the work of the previous steps (explicit), so its error is proportional to the step. The others are implicit.
- **Nodes with several pairs.** The law is evaluated in each condition. If a slave node is paired with several master faces their pressures are different, and a law which is not proportional to the pressure is approximate. In the 3D patch of `tests/test_frictional_laws.py` the difference of the ALM is 0.3% with the automatic penalty and vanishes with it, but in the penalty formulation it is up to 13%. For the same reason, in the penalty formulation the states of these nodes are computed with the mean pressure of their pairs.
- **Direction in the ALM.** When the mortar operators do not change, the slip of the ALM functional is, from the second step, the difference between the increments of the current step and the previous one (`u1old` in `DerivativeDataFrictional`). The laws receive the slip of the current step, but the trial traction and the stick equation use the one of the functional. Then in 3D the direction of the friction may deviate if there are several steps with slip.
- **Axisymmetric conditions.** Their operators include the factor $$2\pi r/t$$, which the slip divided by the weight compensates, but a threshold given as a traction in the penalty formulation does not.

## Sources and verification

| Law | Source |
|---|---|
| `WanheimBay` | T. Wanheim, N. Bay, *A model for friction in metal forming processes*, CIRP Annals 27(1), 189–194, 1978 |
| `RateAndState` | J. H. Dieterich, 1979; A. Ruina, 1983. Regularised form: N. Lapusta et al., 2000, as reproduced in [arXiv:2509.04909](https://arxiv.org/pdf/2509.04909) |

> **Note.** The original paper of `WanheimBay` was not available when the law was implemented, so its equations have not been compared with it line by line. They have been checked against known results: the limit of proportionality of about 1.5 times the yield stress with $$m = 1$$, and the limit $$m\,k$$. Compare them with the original paper before using them in a validation.

Each law is verified with the derivatives by finite differences, the tangent of the conditions, a patch in 2D and 3D with ALM and penalty where the transferred force is the one of the law, and its reduction to a simpler law (`tests/cpp_tests/frictional_laws/`, `tests/test_frictional_laws.py`). The thresholds are also compared with their symbolic definition (`automatic_differentiation/frictional_laws/`).
