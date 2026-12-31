
# Constitutive Laws Application

 |             **Application**             |                                                                                    **Description**                                                                                    |                              **Status**                              | **Authors** |
|:---------------------------------------:|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------:|:--------------------------------------------------------------------:|:-----------:|
| `ConstitutiveLawsApplication` | The *Constitutive Laws Application* contains a series of constitutive laws implementations within *Kratos Multiphysics*. | <img src="https://img.shields.io/badge/Status-%F0%9F%9A%80%20Actively%20developed-Green"  width="300px"> | Alejandro Cornejo Velázquez *(acornejo@cimne.upc.edu )* <br />  Sergio Jimenez Reyes *(sjimenez@cimne.upc.edu)* <br /> Riccardo Rossi *(rrossi@cimne.upc.edu)* <br /> Rubén Zorrilla Martínez *(rzorrilla@cimne.upc.edu)* <br /> Vicente Mataix Ferrándiz *(vmataix@altair.com)*    |


The application includes tests to check the proper functioning of the application.

## 😎 Features:

- **Constitutive laws**
    * *Orthotropic law (Plane stress)*
    * *Hyperelastic laws*
        * Neo-Hookean
        * Kirchhoff
        * Generic laws with SymPy generated strain energies: Saint Venant-Kirchhoff, Neo-Hookean, Mooney-Rivlin, Yeoh, Gent, Arruda-Boyce, Holzapfel-Gasser-Ogden and Ogden, see [below](#-generic-hyperelastic-laws). They have a [thermal version](#thermal-laws)
    * *Small displacement isotropic plasticity laws (just 3D)*
        * Combining:
            * Yield surfaces:
                * VonMises
                * ModifiedMohrCoulomb
                * Tresca
                * DruckerPrager
            * Plastic potential:
                * VonMises
                * ModifiedMohrCoulomb
                * Tresca
                * DruckerPrager
        * Complete list:
            * SmallStrainIsotropicPlasticity3DVonMisesVonMises
            * SmallStrainIsotropicPlasticity3DVonMisesModifiedMohrCoulomb
            * SmallStrainIsotropicPlasticity3DVonMisesDruckerPrager
            * SmallStrainIsotropicPlasticity3DVonMisesTresca
            * SmallStrainIsotropicPlasticity3DModifiedMohrCoulombVonMises
            * SmallStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb
            * SmallStrainIsotropicPlasticity3DModifiedMohrCoulombDruckerPrager
            * SmallStrainIsotropicPlasticity3DModifiedMohrCoulombTresca
            * SmallStrainIsotropicPlasticity3DTrescaVonMises
            * SmallStrainIsotropicPlasticity3DTrescaModifiedMohrCoulomb
            * SmallStrainIsotropicPlasticity3DTrescaDruckerPrager
            * SmallStrainIsotropicPlasticity3DTrescaTresca
            * SmallStrainIsotropicPlasticity3DDruckerPragerVonMises
            * SmallStrainIsotropicPlasticity3DDruckerPragerModifiedMohrCoulomb
            * SmallStrainIsotropicPlasticity3DDruckerPragerDruckerPrager
            * SmallStrainIsotropicPlasticity3DDruckerPragerTresca
    * *Small displacement isotropic damage laws (just 3D)*
        * Combining:
            * Yield surfaces:
                * VonMises
                * ModifiedMohrCoulomb
                * Tresca
                * DruckerPrager
                * Rankine
                * SimoJu
            * Damage potential:
                * VonMises
                * ModifiedMohrCoulomb
                * Tresca
                * DruckerPrager
        * Complete list:
            * SmallStrainIsotropicDamage3DVonMisesVonMises
            * SmallStrainIsotropicDamage3DVonMisesModifiedMohrCoulomb
            * SmallStrainIsotropicDamage3DVonMisesDruckerPrager
            * SmallStrainIsotropicDamage3DVonMisesTresca
            * SmallStrainIsotropicDamage3DModifiedMohrCoulombVonMises
            * SmallStrainIsotropicDamage3DModifiedMohrCoulombModifiedMohrCoulomb
            * SmallStrainIsotropicDamage3DModifiedMohrCoulombDruckerPrager
            * SmallStrainIsotropicDamage3DModifiedMohrCoulombTresca
            * SmallStrainIsotropicDamage3DTrescaVonMises
            * SmallStrainIsotropicDamage3DTrescaModifiedMohrCoulomb
            * SmallStrainIsotropicDamage3DTrescaDruckerPrager
            * SmallStrainIsotropicDamage3DTrescaTresca
            * SmallStrainIsotropicDamage3DDruckerPragerVonMises
            * SmallStrainIsotropicDamage3DDruckerPragerModifiedMohrCoulomb
            * SmallStrainIsotropicDamage3DDruckerPragerDruckerPrager
            * SmallStrainIsotropicDamage3DDruckerPragerTresca
            * SmallStrainIsotropicDamage3DRankineVonMises
            * SmallStrainIsotropicDamage3DRankineModifiedMohrCoulomb
            * SmallStrainIsotropicDamage3DRankineDruckerPrager
            * SmallStrainIsotropicDamage3DRankineTresca
            * SmallStrainIsotropicDamage3DSimoJuVonMises
            * SmallStrainIsotropicDamage3DSimoJuModifiedMohrCoulomb
            * SmallStrainIsotropicDamage3DSimoJuDruckerPrager
            * SmallStrainIsotropicDamage3DSimoJuTresca

- **Utilities**
    * *Generic constitutive laws utilities*
    * *Tangent operator AD* 

- **Processes**
    * *Automatic initial damage*
    * *Advance in time HCF*

- **Several python unittest, including Validation tests, and several cpp tests**

## 🧬 Generic hyperelastic laws:

The laws `GenericHyperElastic<Potential><Type>Law` share one implementation of the stresses and constitutive matrices, which only needs the strain energy and its derivatives. These are written once in SymPy, and the C++ code is generated offline.

- `<Type>` is `3D`, `PlaneStrain2D`, `PlaneStress2D` or `Axisymmetric2D`
- `<Potential>` is one of the following ones, where $\bar{I}_1$, $\bar{I}_2$ and $\bar{\lambda}_a$ are isochoric quantities and $U(J) = \frac{K}{4}(J^2 - 1 - 2 \ln J)$ with $K$ = `BULK_MODULUS`:

| `<Potential>` | Strain energy | Variables |
|:--|:--|:--|
| `SaintVenantKirchhoff` | $\frac{\lambda}{2} (tr E)^2 + \mu\, E : E$ | `YOUNG_MODULUS`, `POISSON_RATIO` |
| `NeoHookean` | $\frac{\mu}{2} (I_1 - 3) - \mu \ln J + \frac{\lambda}{2} \ln^2 J$ | `YOUNG_MODULUS`, `POISSON_RATIO` |
| `NeoHookeanDecoupled` | $C_{10} (\bar{I}_1 - 3) + U$ | `C10`, `BULK_MODULUS` |
| `MooneyRivlin` | $C_{10} (\bar{I}_1 - 3) + C_{01} (\bar{I}_2 - 3) + U$ | `C10`, `C01`, `BULK_MODULUS` |
| `Yeoh` | $\sum_{i=1}^3 C_{i0} (\bar{I}_1 - 3)^i + U$ | `C10`, `C20`, `C30`, `BULK_MODULUS` |
| `Gent` | $-\frac{\mu J_m}{2} \ln\left(1 - \frac{\bar{I}_1 - 3}{J_m}\right) + U$ | `SHEAR_MODULUS`, `GENT_JM`, `BULK_MODULUS` |
| `ArrudaBoyce` | Five terms expansion of the eight-chain model $+ U$ | `SHEAR_MODULUS`, `ARRUDA_BOYCE_LOCKING_STRETCH`, `BULK_MODULUS` |
| `HGO` | $C_{10} (\bar{I}_1 - 3) + \frac{k_1}{2 k_2} \sum_{i=4,6} \left(e^{k_2 (I_i - 1)^2} - 1\right) + U$, only with the fibres where $I_i > 1$ | `C10`, `HGO_K1`, `HGO_K2`, `FIBER_DIRECTION_1`, `FIBER_DIRECTION_2`, `BULK_MODULUS` |
| `Ogden` | $\sum_p \frac{2 \mu_p}{\alpha_p^2} (\bar{\lambda}_1^{\alpha_p} + \bar{\lambda}_2^{\alpha_p} + \bar{\lambda}_3^{\alpha_p} - 3) + U$ | `OGDEN_MU`, `OGDEN_ALPHA` (vectors), `BULK_MODULUS` |

The laws are selected by name in the materials file, or with `HyperElasticFactory` and the keys `potential` and `law_type` (`3D` by default):

```json
{
    "properties" : [{
        "model_part_name" : "Structure.rubber",
        "properties_id"   : 1,
        "Material"        : {
            "constitutive_law" : {"name" : "GenericHyperElasticMooneyRivlin3DLaw"},
            "Variables"        : {"C10" : 0.3e6, "C01" : 0.08e6, "BULK_MODULUS" : 40.0e6},
            "Tables"           : {}
        }
    },{
        "model_part_name" : "Structure.membrane",
        "properties_id"   : 2,
        "Material"        : {
            "constitutive_law" : {"name" : "HyperElasticFactory", "potential" : "Ogden", "law_type" : "PlaneStress2D"},
            "Variables"        : {"OGDEN_MU" : [0.5e6, 0.1e6], "OGDEN_ALPHA" : [1.3, 5.0], "BULK_MODULUS" : 40.0e6, "THICKNESS" : 0.001},
            "Tables"           : {}
        }
    }]
}
```

Notes:
- The fibre directions are given in the material axes of the element, and they are normalised. In plane stress they must be in the plane or normal to it.
- In plane stress the Cauchy stress refers to the undeformed thickness, as the updated Lagrangian elements need. This is the same convention of `KirchhoffSaintVenantPlaneStress2DLaw`. The true Cauchy stress is this one divided by the stretch of the thickness.
- The Kirchhoff and Cauchy responses give the Almansi strain, and the PK1 and PK2 ones the Green-Lagrange strain.

### Thermal laws

The laws `GenericThermalHyperElastic<Potential><Type>Law` consider the thermal expansion, for all the potentials and types above. They follow the multiplicative decomposition of the deformation gradient described in section 2 of [1], $F = F_e F_\theta$, with an isotropic thermal part $F_\theta = \vartheta I$:

| | Expression |
|:--|:--|
| Thermal stretch | $\vartheta = \exp \int_{\theta_0}^{\theta} \alpha\, d\theta$ |
| Elastic strain | $E_e = \frac{1}{\vartheta^2} \left(E - \frac{\vartheta^2 - 1}{2} I\right)$ |
| Strain energy per unit of undeformed volume | $\vartheta^3\, W(E_e, \theta)$ |
| PK2 stress and constitutive tensor | $S = \vartheta \frac{\partial W}{\partial E_e}$, $\frac{\partial S}{\partial E} = \frac{1}{\vartheta} \frac{\partial^2 W}{\partial E_e^2}$ |

They need the nodal variable `TEMPERATURE` and these properties, in addition to the ones of the potential:
- `REFERENCE_TEMPERATURE`, $\theta_0$. It can be also set in the geometry of the elements.
- `THERMAL_EXPANSION_COEFFICIENT`, $\alpha$. If it depends on the temperature, a table for `TEMPERATURE` is enough, without an accessor. The table must have the instantaneous coefficient, not the mean one from the reference temperature.

The parameters of the potential can depend on the temperature with a table and its accessor, except `OGDEN_MU` and `OGDEN_ALPHA`. For example:

```json
"Material" : {
    "constitutive_law" : {"name" : "GenericThermalHyperElasticMooneyRivlin3DLaw"},
    "Variables"        : {"C10" : 0.3e6, "C01" : 0.08e6, "BULK_MODULUS" : 40.0e6, "REFERENCE_TEMPERATURE" : 20.0},
    "Tables"           : {
        "TEMPERATURE_vs_C10" : {
            "input_variable"  : "TEMPERATURE",
            "output_variable" : "C10",
            "data"            : [[0.0, 0.3e6], [100.0, 0.2e6]]
        },
        "TEMPERATURE_vs_ALPHA" : {
            "input_variable"  : "TEMPERATURE",
            "output_variable" : "THERMAL_EXPANSION_COEFFICIENT",
            "data"            : [[0.0, 1.6e-4], [100.0, 2.0e-4]]
        }
    },
    "accessors"        : {
        "accessor_C10" : {
            "accessor_type" : "table_accessor",
            "properties"    : {
                "table_input_variable"      : "TEMPERATURE",
                "table_output_variable"     : "C10",
                "table_input_variable_type" : "node_historical"
            }
        }
    }
}
```

With `HyperElasticFactory`, add the key `"thermal" : true`. The laws can be used with the `ThermoMechanicallyCoupled` solver of the `ConvectionDiffusionApplication`. The strain given as a result is the total one, and the deformation does not affect the temperature.

[1] V.A. Lubarda, *Constitutive theories based on the multiplicative decomposition of deformation gradient: Thermoelasticity, elastoplasticity, and biomechanics*. Applied Mechanics Reviews 57(2), 95-108 (2004). DOI: 10.1115/1.1591000

### Adding a potential

As an example, these are the steps to add the potential of Isihara, $C_{10} (\bar{I}_1 - 3) + C_{20} (\bar{I}_1 - 3)^2 + C_{01} (\bar{I}_2 - 3) + U$:

1. Add an entry to `POTENTIALS` in [`generate_hyperelastic_potentials.py`](python_scripts/symbolic_generation/hyperelastic_potentials/generate_hyperelastic_potentials.py). The available keys are documented there.

    ```python
    "Isihara": {
        "brief": "Isihara potential with isochoric-volumetric split",
        "energy": C10 * (Ibar1 - 3) + C20 * (Ibar1 - 3)**2 + C01 * (Ibar2 - 3),
        "volumetric": "simo_taylor",
        "variables": {C10: "C10", C20: "C20", C01: "C01"},
        "shear": 2 * (C10 + C01),
    },
    ```

2. Regenerate the headers. This requires SymPy, but not a compiled Kratos. The script fails if the undeformed configuration has energy or stresses, or if its tangent does not match the initial moduli.

    ```console
    python3 python_scripts/symbolic_generation/hyperelastic_potentials/generate_hyperelastic_potentials.py
    ```

3. Add one line to the list in [`generic_hyper_elastic_potentials.h`](custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h). It instantiates, registers, exposes to Python and tests the four laws and their thermal versions:

    ```cpp
    MACRO(Isihara, GenericHyperElasticLaw3D)
    ```

If the potential needs a new variable, define it as usual in `constitutive_laws_application_variables.h/.cpp`, `constitutive_laws_application.cpp` and `custom_python/constitutive_laws_python_application.cpp`, and give it a value in `AllProperties` of `tests/cpp_tests/test_generic_hyperelastic_laws.cpp`.

The generated headers must not be edited by hand. The option `--check` of the script, which is also run by the tests, verifies that they are up to date.

## ⚙️ Examples:

Examples can be found [in the same folder as the *Structural Mechanics Application*](https://github.com/KratosMultiphysics/Examples/tree/master/structural_mechanics).