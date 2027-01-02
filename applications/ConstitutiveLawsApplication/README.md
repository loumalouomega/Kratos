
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
        * Mooney-Rivlin, Yeoh, Ogden and compressible foam: `HyperElastic{MooneyRivlin,Yeoh,Ogden,Foam}{3D,PlaneStrain2D,PlaneStress2D,Axisymmetric2D}Law`. The plane stress ones also work in membranes. A new potential only needs its derivatives (see `finite_strains/hyperelasticity/potentials`). `hyperelastic_fit.py` fits the parameters to tests, and checks the stability of the material
        * Viscoelastic rubber: `ViscoHyperelastic{3D,PlaneStrain2D,PlaneStress2D,Axisymmetric2D}Law`, with one of the previous laws as `"base_law"`. It has the series `VISCO_HYPERELASTIC_RATIOS` and `VISCO_HYPERELASTIC_TIMES` (relative to the long-term modulus), and, if their parameters are given, the effect of the temperature (`WLF_C1`, `WLF_C2`, `REFERENCE_TEMPERATURE`) and the softening after the first load (Mullins effect, `MULLINS_R`, `MULLINS_M`, `MULLINS_BETA`).

            | Law | Energy | Parameters |
            |---|---|---|
            | Mooney-Rivlin | `C10 (I1 - 3) + C01 (I2 - 3) + U(J)` | `HYPERELASTIC_C10`, `HYPERELASTIC_C01` |
            | Yeoh | `C10 (I1 - 3) + C20 (I1 - 3)^2 + C30 (I1 - 3)^3 + U(J)` | `HYPERELASTIC_C10`, `HYPERELASTIC_C20`, `HYPERELASTIC_C30` |
            | Ogden | `sum 2 mu/a^2 (l1^a + l2^a + l3^a - 3) + U(J)` | `OGDEN_SHEAR_MODULI`, `OGDEN_EXPONENTS` |
            | Foam | `sum 2 mu/a^2 (l1^a + l2^a + l3^a - 3 + (J^(-a b) - 1)/b)`, `b = nu/(1 - 2 nu)` | `OGDEN_SHEAR_MODULI`, `OGDEN_EXPONENTS`, `OGDEN_POISSON_RATIOS` |

            `U(J) = K/2 (J - 1)^2`, with `BULK_MODULUS`, or `POISSON_RATIO` and the initial shear modulus. The invariants and stretches are the isochoric ones, except in the foam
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

    * *Plane strain and axisymmetric versions of the laws above*. They use the 3D law, so they include the out of plane stress. The name has `PlaneStrain` or `Axisymmetric` in the place of `3D`, for example `SmallStrainIsotropicPlasticityPlaneStrainVonMisesVonMises`. The isotropic and kinematic plasticity, damage and thermal damage laws have them. The plane strain laws of the previous versions neglected the out of plane stress in the yield surface: they are still available with the prefix `Legacy`, and will be removed
    * *Finite strain plasticity*. `FiniteStrainIsotropicPlasticity` and `FiniteStrainKinematicPlasticity` with the types `3D`, `PlaneStrain`, `PlaneStress` and `Axisymmetric` and the same surfaces, for example `FiniteStrainIsotropicPlasticity3DVonMisesVonMises`. They are the small strain laws in the logarithmic space. The ones of the previous versions gave a wrong stress when the material rotates: they are still available with the prefix `Legacy`, and will be removed
    * *Laws that use any 3D law*, which is given in the material file with `"constitutive_law" : {"name" : "...", "base_law" : "SmallStrainJ2Plasticity3DLaw"}`
        * `PlaneStrainReduction2DLaw` and `AxisymmetricReduction2DLaw`. The out of plane stress is in `OUT_OF_PLANE_STRESS`
        * `PlaneStressReduction2DLaw` (plane stress elements and layers of shells) and `UniaxialReduction1DLaw` (trusses). The strains of the components with zero stress are computed in each integration point, and the one in the thickness is in `OUT_OF_PLANE_STRAIN`
        * `ViscousStabilisation3DLaw`, `ViscousStabilisationAxisymmetric2DLaw`, `ViscousStabilisation2DLaw` and `ViscousStabilisation1DLaw`. A Maxwell branch (`VISCOUS_STABILISATION_STIFFNESS`, `VISCOUS_STABILISATION_TIME`) in parallel with a law of the same strain size, to help the convergence of the softening laws. `viscous_stabilisation_report_process` compares the viscous energy with the total one
        * `LogarithmicStrain3DLaw`, `LogarithmicStrainPlaneStrain2DLaw`, `LogarithmicStrainPlaneStress2DLaw` and `LogarithmicStrainAxisymmetric2DLaw`: finite strains with a small strain law, for the total and updated Lagrangian elements. The plastic and elastic logarithmic strains are added, which is an approximation with large rotations of the plastic flow or large anisotropic plastic strains
    * *Laws with implicit integration* (`3D`, `PlaneStrain2D` and `Axisymmetric2D`; the rest with the laws above)
        * `SmallStrainImplicitVonMises3DLaw`: von Mises with linear and exponential isotropic hardening
        * `SmallStrainImplicitLemaitreCreep3DLaw`: creep of metals, `dp/dt = (J / (CREEP_K p^CREEP_M_INVERSE))^CREEP_N`. Without `CREEP_M_INVERSE` it is the law of Norton. `CREEP_THETA` is 1 (backward Euler, default) or 0.5 (midpoint rule, of second order, with steps smaller than the relaxation time)
        * `SmallStrainImplicitKachanovCreepDamage3DLaw` and `SmallStrainImplicitHayhurstCreepDamage3DLaw`: creep with damage until the rupture. The first one has the creep of the previous law and the damage of Kachanov and Rabotnov, with the equivalent stress of Hayhurst (`CREEP_DAMAGE_RESISTANCE`, `CREEP_DAMAGE_R`, `CREEP_DAMAGE_K`, `CREEP_DAMAGE_ALPHA`, `CREEP_DAMAGE_BETA`). The second one is for ferritic steels, with primary hardening, coarsening of the precipitates and cavitation. The equations are in `custom_constitutive/small_strains/implicit/models/creep_damage_models.h`. The largest damage is 0.99: remove the elements with `element_deactivation_process` and a threshold of 0.98. The size of the steps can be chosen with a limit of `DAMAGE_INCREMENT` in the `event_step_controller`. The damage localises, so after the first crack the result depends on the mesh
        * `SmallStrainImplicitGTN3DLaw` and `SmallStrainImplicitRousselier3DLaw` (also axisymmetric and plane strain): ductile fracture of metals by the growth, nucleation and coalescence of voids, with `POROSITY` as initial porosity. `f` is extrapolated from the last step (`POROSITY_EXTRAPOLATION`, 0.5 by default), so the plasticity of the step has only one solution. For large strains use them as `base_law` of the logarithmic laws, and elements without volumetric locking, such as the quadratic ones with reduced integration. They have softening, so the size of the elements is a parameter of the material. See `ductile_damage_models.h` for the parameters
        * `SmallStrainImplicitMultiphaseSteel3DLaw` (also axisymmetric and plane strain): steels with transformations of phase, for welding and quenching: volume change, transformation plasticity, yield stress and hardening of each phase, recovery and annealing. The phases are nodal variables (`FERRITE_FRACTION`, `PEARLITE_FRACTION`, `BAINITE_FRACTION`, `MARTENSITE_FRACTION`), which are calculated from the temperature by `metallurgical_phases_process`, or by the `"metallurgy_settings"` of the coupled solver of the `ConvectionDiffusionApplication`, also with the latent heat. The diagrams of the steel are tables, see `custom_utilities/metallurgical_kinetics.h`
        * `SmallStrainImplicitChaboche3DLaw`: cyclic plasticity and viscoplasticity of metals with up to five back stresses (`CHABOCHE_C`, `CHABOCHE_GAMMA`), isotropic hardening, Norton viscosity, memory of the strain range, static recovery, ratcheting with loads that are not proportional, and parameters that depend on the temperature. The equations and the parameters are in `custom_constitutive/small_strains/implicit/models/chaboche_equations.h`. `UniaxialChabocheLaw` is the version for trusses and fibres
        * `SmallStrainImplicitLeeFenves3DLaw`: plastic damage of concrete (Lubliner, Lee and Fenves), with different strengths, fracture energies and damages in tension and compression, permanent strains and recovery of the stiffness when the cracks close. The equations and the parameters are in `custom_constitutive/small_strains/implicit/models/lee_fenves_model.h`. For plane stress use `PlaneStressReduction2DLaw`, and for a viscous regularisation `ViscousStabilisation3DLaw`
        * `SmallStrainKelvinChainCreep3DLaw` and `SmallStrainBurgersCreep3DLaw`: long-term strains of concrete, with basic creep (a Kelvin chain with ageing, or a Burgers model whose creep is a logarithm of the time), drying creep, drying and autogenous shrinkage, and thermal strain. They read the nodal historical variables `RELATIVE_HUMIDITY`, `WATER_CONTENT`, `HYDRATION_DEGREE` and `TEMPERATURE` if the model part has them. `SmallStrainKelvinChainCreepMuDamage3DLaw` and `SmallStrainBurgersCreepMuDamage3DLaw` add the damage of `SmallStrainMuDamage3DLaw`. The equations and the parameters are in `custom_constitutive/small_strains/explicit/models/concrete_creep_model.h` and `concrete_basic_creep_models.h`. The script `concrete_creep_tools.py` calculates the chain from the functions of EN 1992-1-1, of the Model Code 2010, of the models B3 and B4, or any other one. All of them have also the `PlaneStrain2D` and `Axisymmetric2D` versions
        * `ConcreteSwelling3DLaw`: alkali-aggregate reaction and delayed ettringite in concrete, on top of any 3D law (`"base_law"`: elastic, creep, damage...). Kinetics of Larive with temperature, expansion that depends on the stress and goes to the less compressed directions, or pressure of the gel in the pores, and loss of stiffness and strength. For plane strain and axisymmetric problems put it inside `PlaneStrainReduction2DLaw` or `AxisymmetricReduction2DLaw`
        * `SmallStrainNortonHoff3DLaw` (also axisymmetric and plane strain): regularised rigid-plastic material of Von Mises or Drucker-Prager (`DRUCKER_PRAGER_COEFFICIENT`) for the limit analysis of the module `limit_analysis` of `StructuralMechanicsApplication`. The displacements are velocities
        * `SmallStrainImplicitModifiedCamClay3DLaw` and `SmallStrainImplicitBarcelonaBasic3DLaw`: modified Cam-Clay for clays, and the Barcelona Basic Model for unsaturated soils, which reads the suction in the nodal historical variable `SUCTION`. Both need an initial compressive stress. The equations and the parameters are in `custom_constitutive/small_strains/implicit/models/critical_state_model.h`. `SmallStrainSwellingClay3DLaw` is an elastic law for clays that swell, such as the bentonite. In GeoMechanicsApplication they are used inside `GeoSolidLawAdapterPlaneStrain2D` and `GeoSolidLawAdapter3D`
        * `SmallStrainImplicitHoekBrown3DLaw`, `SmallStrainImplicitMohrCoulomb3DLaw` and `SmallStrainImplicitSmoothMohrCoulomb3DLaw`: generalised Hoek-Brown for rocks (`GEOLOGICAL_STRENGTH_INDEX`, `HOEK_BROWN_MI` and `DISTURBANCE_FACTOR`, or `HOEK_BROWN_MB`, `HOEK_BROWN_S` and `HOEK_BROWN_A`), and Mohr-Coulomb with its corners or rounded. They have non-associated flow, softening with `SOFTENING_PLASTIC_STRAIN` (regularised with `SOFTENING_REFERENCE_LENGTH`), and `STRENGTH_REDUCTION_FACTOR` for the safety factor of slopes. The parameters are in `custom_constitutive/small_strains/implicit/models/principal_stress_criteria.h`. In the corners the stiffness of some shear strains is zero. If Newton does not converge, use the smooth law
        * `SmallStrainImplicitIwan3DLaw`: cyclic behaviour of soils with small strains (parallel elements of Iwan). The modulus and the damping follow a curve given by `REFERENCE_SHEAR_STRAIN` and `BACKBONE_EXPONENT`, or by the table `BACKBONE_SHEAR_STRAINS` and `BACKBONE_MODULUS_RATIOS`, and the rule of Masing
        * `SmallStrainImplicitCamClayIwan3DLaw`: modified Cam-Clay in parallel with the elements of Iwan. `CRITICAL_STATE_SHEAR_RATIO` is the fraction of `SHEAR_MODULUS` that Cam-Clay has
        * `SmallStrainImplicitHardeningSoilSmall3DLaw`: double hardening of soils (shear and cap) with the usual parameters (`SECANT_MODULUS_50`, `OEDOMETER_MODULUS`, `UNLOADING_MODULUS`, `NORMAL_EARTH_PRESSURE_COEFFICIENT`), and the stiffness of small strains with `SMALL_STRAIN_SHEAR_MODULUS` and `REFERENCE_SHEAR_STRAIN`
        * `SmallStrainImplicitDistributedCracking3DLaw`: damage of reinforced concrete with a regular spacing of the cracks (`CRACK_SPACING`). Closing of cracks and compression without softening. In plain concrete, or with a low amount of steel, the damage is in one row of elements
    * *Damage of concrete*: `SmallStrainMazarsDamage3DLaw` and `SmallStrainMuDamage3DLaw`, with `PlaneStrain2D` and `Axisymmetric2D` versions, and `UniaxialMazarsDamageLaw` and `UniaxialMuDamageLaw` for fibres. The mu model recovers the stiffness when the cracks close. With `FRACTURE_ENERGY_TENSION` and `FRACTURE_ENERGY_COMPRESSION`, in the place of `MAZARS_B_TENSION` and `MAZARS_B_COMPRESSION`, the energy does not depend on the mesh. `TANGENT_OPERATOR_ESTIMATION = 3` gives the secant matrix
    * *Phase field of fracture*: `SmallStrainPhaseField3DLaw`, `SmallStrainPhaseFieldPlaneStrain2DLaw` and `SmallStrainPhaseFieldAxisymmetric2DLaw`, for the solver `phase_field_fracture` of the `StructuralMechanicsApplication`. `PHASE_FIELD_ENERGY_SPLIT` is the part of the energy that opens cracks: `rankine`, `spectral`, `volumetric_deviatoric`, `no_tension` or `none`
    * *High cycle fatigue laws* (`SmallStrainHighCycleFatigue3DLaw...`). With `"RAINFLOW_COUNTING" : true` in the material they take the cycles of the rainflow method, which are right also when the amplitude changes in each cycle
    * *Plates of reinforced concrete*: `ReinforcedConcretePlateConstitutiveLaw`, for the shells with 8 generalised strains. Cracking and yielding with the forces and moments of the section, without layers. The parameters come from `reinforced_concrete_plate_identification.py`, with the data of the section or with curves
    * *Reinforcement mats*: `ReinforcementMembraneLaw` for membranes, and `ReinforcedShellSectionLaw` for the shells with 8 generalised strains, where the mats are added to other law of the section (`"base_law"`). Each item of `"grids"` has the area by unit of width, the angle with the first local axis, the offset, any uniaxial law and, optionally, corrosion and rupture. The membranes can share the nodes of the solids, be tied to them with `EmbeddedEntityUtility.TieNodes`, or be joined with cohesive elements if there is bond slip
    * *Uniaxial laws* for trusses and fibres
        * `UniaxialMenegottoPintoLaw`: cyclic law of steel bars. Optional isotropic hardening (`MENEGOTTO_PINTO_A3`, `MENEGOTTO_PINTO_A4`), buckling (`BAR_SLENDERNESS`) and rupture (`ULTIMATE_STRAIN`). For a corroded bar use its remaining area and a smaller `ULTIMATE_STRAIN`
        * `UniaxialKentParkConcreteLaw`: cyclic law of concrete, with softening in tension and compression that depends on the length of the element, so the energy does not depend on the mesh
        * `UniaxialPrestressingSteelLaw`: elastic steel with the relaxation of EN 1992-1-1 (`PRESTRESSING_STEEL_STRENGTH`, `RELAXATION_LOSS_1000H`, `RELAXATION_CLASS`), with the equivalent time of its annex D if the strain changes
    * *Cohesive laws* for the interface elements of the *Structural Mechanics Application* (`SmallDisplacementCohesiveElement2D4N`...), with the names `2D` and `3D`. The strain is the opening: first the sliding, then the normal
        * `LinearCohesive3DLaw`: two stiffnesses, `COHESIVE_NORMAL_STIFFNESS` and `COHESIVE_SHEAR_STIFFNESS`
        * `MixedModeBilinearCohesive3DLaw`: damage for delamination and adhesives with the energy of Benzeggagh and Kenane. Optional viscosity (`DAMAGE_RELAXATION_TIME`) and fatigue with the law of Paris (`PARIS_COEFFICIENT`, `PARIS_EXPONENT`), in which the time is the number of cycles. For the fatigue add `cohesive_fatigue_process`, which calculates the length of the process zone so that the crack grows with the law of Paris
        * `ParkPaulinoRoeslerCohesive3DLaw`: potential-based law with a different energy, strength and shape of the softening in each mode
        * `FrictionalJoint3DLaw`: joints of dams and of rock. Hyperbolic closure, friction, a bond that breaks with the opening and the slip, uplift with a given `WATER_PRESSURE` (`joint_uplift_process`), and grouting and sawing (`joint_construction_process`). The interface elements of the *Poromechanics Application* add the flow of the water with the opening
    * *Laws of piles* for `EmbeddedBeamInterfaceElement` of the *Structural Mechanics Application*, in 2D and 3D. The strain is the displacement of the ground relative to the beam, first the axial one, and the stress is a force per unit length
        * `PileShaftInterface3DLaw`: elastic stiffnesses `PILE_SHAFT_AXIAL_STIFFNESS` and `PILE_SHAFT_LATERAL_STIFFNESS`, and optional strengths, `PILE_SHAFT_AXIAL_STRENGTH` and `PILE_SHAFT_LATERAL_STRENGTH`, in an ellipse with kinematic hardening (`PILE_SHAFT_HARDENING_MODULUS`)
        * `PileTipInterface3DLaw`: base with compression only, `PILE_TIP_STIFFNESS` and `PILE_TIP_STRENGTH`, with permanent settlement
    * *Connections*: `DiscreteLaw`, for `DiscreteElement3D2N` and `DiscreteElement3D1N` of the *Structural Mechanics Application*. Its `"components"` act in parallel, each one in some directions: springs and dampers, any uniaxial law, plasticity, stops with friction, friction pendulums, Bouc-Wen isolators, power-law dampers, Zener, impacts that crush the stop, wall-slab hinges, shallow footings that slide, sink and lift (with `footing.py` for their stiffnesses and results), and a stabilizer for static analyses. The settings are in `custom_constitutive/discrete/discrete_law.h`
    - **Laws compiled by the user**. The library runs its own machine code: only use the ones that you trust
        * `Umat3DLaw`, `UmatPlaneStrain2DLaw`, `UmatPlaneStress2DLaw` and `UmatAxisymmetric2DLaw`. Libraries with a `UMAT` subroutine (Fortran, C or C++), in small or finite strain. All the arguments have a value. See the settings and the meaning of the arguments in `custom_constitutive/user_materials/umat_constitutive_law.h`
        * `MGIS3DLaw`, `MGISPlaneStrain2DLaw`, `MGISPlaneStress2DLaw` and `MGISAxisymmetric2DLaw`. Behaviours written with [MFront](https://thelfer.github.io/tfel/web/index.html) and compiled with `mfront --obuild --interface=generic file.mfront`, in small or finite strain. Kratos must be configured with `-DUSE_MGIS=ON`, with [MFrontGenericInterfaceSupport](https://thelfer.github.io/mgis/web/index.html) installed (`-DMGIS_DIR=path` if CMake does not find it). The versions of MGIS and TFEL must be compatible, and the library must be compiled with the same TFEL. `GetMFrontBehaviourInformation(library, behaviour, hypothesis)` gives the names of the variables and parameters. See the settings in `custom_constitutive/user_materials/mgis_constitutive_law.h`

        ```json
        "constitutive_law" : {
            "name"                : "MGIS3DLaw",
            "library"             : "src/libBehaviour.so",
            "behaviour"           : "Norton",
            "material_properties" : {"YoungModulus" : "YOUNG_MODULUS", "NortonExponent" : 4.0}
        }
        ```

- **Utilities**
    * *Generic constitutive laws utilities*
    * *Tangent operator AD* 

- **Processes**
    * *Automatic initial damage*
    * *Advance in time HCF*
    * *Fatigue of cohesive cracks*: `cohesive_fatigue_process`, for interfaces with one crack front
    * *IMPL-EX*: `IMPLEX_INTEGRATION : true` in the material of the laws `SmallStrainMuDamage`, `SmallStrainMazarsDamage`, `SmallStrainImplicitVonMises` and `SmallStrainImplicitLemaitreCreep` extrapolates the damage or the plastic flow from the last step, so each step is linear. For the size of the steps use the `event_step_controller` of the *Structural Mechanics Application* with `"maximum_growth" : 1.2, "minimum_cut" : 0.5` and the limit `{"variable" : "IMPLEX_INCREMENT", "location" : "integration_points", "target" : 0.02}`. `IMPLEX_ERROR` is the error of the extrapolation
    * *Elastic predictor* of the `path_following` strategy, for the same laws and `MixedModeBilinearCohesive`. The step is the relative excess over the yield stress, the increment of the damage relative to the part without damage, or the increment of the opening relative to the one of the softening
    * *Identification of parameters*: `material_identification.py` fits the parameters of any law to tension, cyclic, creep, relaxation, triaxial and oedometer tests, or to other models as finite element ones, with bounds and several starts. It gives the confidence intervals and the correlations, and says which parameters the data do not determine
    * *Material stability*: `material_stability_process` gives the loss of ellipticity of the law (`LOCALIZATION_INDICATOR`, with the normal of the band) and how far the load is from a proportional one (`STRESS_PATH_INDICATOR`)

- **Several python unittest, including Validation tests, and several cpp tests**

## ⚙️ Examples:

Examples can be found [in the same folder as the *Structural Mechanics Application*](https://github.com/KratosMultiphysics/Examples/tree/master/structural_mechanics).