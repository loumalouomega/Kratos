# Structural Mechanics Application

 |             **Application**             |                                                                                    **Description**                                                                                    |                              **Status**                              | **Authors** |
|:---------------------------------------:|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------:|:--------------------------------------------------------------------:|:-----------:|
| `StructuralMechanicsApplication` | The *Structural Mechanics Application* contains a series of structural elements, as well as solid elements,  the corresponding strategies, solvers and *Constitutive Laws Application* within *Kratos Multiphysics*. | <img src="https://img.shields.io/badge/Status-%F0%9F%9A%80%20Actively%20developed-Green"  width="300px"> | @KratosMultiphysics/structural-mechanics   |

<p align="center">
  <img src="https://github.com/KratosMultiphysics/Examples/raw/master/structural_mechanics/validation/beam_roll_up/data/rollup.gif" alt="Solution" style="width: 300px;"/>
  <img src="https://github.com/KratosMultiphysics/Examples/raw/master/structural_mechanics/use_cases/tensile_test_example/data/animation.gif" alt="Solution" style="width: 300px;"/>
  <img src="https://github.com/KratosMultiphysics/Examples/raw/master/structural_mechanics/validation/beam_shallow_angled_structure/data/shallowAngleBeam.gif" alt="Solution" style="width: 300px;"/>
  <img src="https://github.com/KratosMultiphysics/Examples/raw/master/structural_mechanics/validation/catenoid_formfinding/data/catenoid_normal.gif" alt="Solution" style="width: 300px;"/>
  <img src="https://github.com/KratosMultiphysics/Examples/raw/master/structural_mechanics/validation/four_point_sail_formfinding/data/fourpoint_sail.gif" alt="Solution" style="width: 300px;"/>
  <img src="https://github.com/KratosMultiphysics/Examples/raw/master/structural_mechanics/validation/two_dimensional_circular_truss_arch_snapthrough/data/DispCtrl.gif" alt="Solution" style="width: 300px;"/>
</p>

The application includes tests to check the proper functioning of the application.

## Features:

- **A set of *Neumann* conditions**:
     * *Point loads (loads applied directly on the nodes)*
     * *Point moment (a discret moment applied directly on the nodes)*
     * *Line load (a distributed load applied over a line)*
     * *Surface load (a distributed load applied over a face)*
     * *A simple point contact conditions based on the distance*

- **Solid elements**:
    * *Small displacement elements*
        * Irreducible (pure displacement)
        * Mixed formulation ($BBar$)
        * Mixed formulation ($U-\varepsilon$)
    * *Total Lagrangian elements*
        * Irreducible (pure displacement)
        * Mixed formulation ($U-\Delta V/V$)
        * Mixed formulation ($Q1P0$)
        * Mixed formulation ($U-P-\theta$), for materials almost without changes of volume, with small (`SmallDisplacementMixedUPThetaElement`) and finite strains (`TotalLagrangianMixedUPThetaElement`), in plane strain, axisymmetry (with the laws of 4 strains) and 3D. It works with any law, for instance plasticity with the `LogarithmicStrain...Law` wrappers. The quadratic ones are the recommended, and the linear ones are stabilised. The solver needs `"volumetric_strain_dofs"` and `"pressure_dofs"`, and a linear solver for matrices that are not positive, as `LinearSolversApplication.sparse_lu`
    * *Updated Lagrangian* elements *irreducible (pure displacement)*
    * *Total Lagrangian prismatic solid-shell element (*SPrism*)*

- **Structural elements**:
    * *Zero-dimensional elements* :
        * Nodal concentrated element (both 2D/3D). Includes nodal damping, nodal mass and nodal stiffness
    * *Uni-dimensional elements* :
        * Spring-damper element (3D)
        * Cable element (3D)
        * Truss element (3D)
        * Corrotational beam element (both 2D/3D)
        * Force based beam elements with small displacements (`ForceBasedBeamElement2D2N` and `ForceBasedBeamElement3D2N`), exact in equilibrium: one element for each column or beam, also with plastic sections. `INTEGRATION_ORDER` is the number of points of Gauss-Lobatto (5 by default). With `PLASTIC_HINGE_LENGTH` the ends have that weight, so the softening does not depend on the number of points
        * Thin-walled beams with warping (Vlasov): `WarpingBeamElement3D2N`, and `LargeRotationWarpingBeamElement3D2N` with large rotations, which gives the lateral buckling of beams and the buckling of columns with flexure and torsion. The seventh degree of freedom is the rate of twist `WARPING`, with the bimoment `WARPING_MOMENT`: add them in `"auxiliary_dofs_list"` and `"auxiliary_reaction_list"` of the solver. The nodes are in the centroid, and the shear centre can be in another point. The laws are `WarpingBeamElasticConstitutiveLaw` (`CROSS_AREA`, `I22`, `I33`, `IT`, `WARPING_CONSTANT`, `SHEAR_CENTER_Y/Z`, `WAGNER_COEFFICIENT_Y/Z`) and `FiberSectionWithWarpingConstitutiveLaw` with uniaxial laws in the fibres. `section_properties_solver` calculates all the constants (`AssignWarpingToProperties`) and the fibres (`CreateFiberSectionSettings(order, True)`). `warping_joint_process` blocks, frees or transmits the warping in the joints of a frame. The shear strain and the inertia of the warping are not considered
    * *Two-dimensional elements* :
        * Membrane (pre-stressed)
        * Isotropic shell element
        * Thin shell (Quadrilateral and triangular)
        * Thick shell (Quadrilateral and triangular)
    * *Interface elements* for delamination, adhesives and discrete cracks, with the cohesive laws of the [`ConstitutiveLawsApplication`](../ConstitutiveLawsApplication/README.md) or the ones of the Poromechanics Application:
        * `SmallDisplacementCohesiveElement` with `2D4N`, `2D6N`, `3D6N`, `3D8N`, `3D12N` and `3D16N`, and `LargeRotationCohesiveElement` with the same geometries, which takes the axes from the deformed middle surface. `AxisymSmallDisplacementCohesiveElement` with `2D4N` and `2D6N`
        * The thickness can be zero. The nodes are the ones of the lower side and then the ones of the upper side in the same order, except in `2D4N`, which is counterclockwise
        * `insert_interface_elements_process` separates two sub model parts and creates the elements between them. It prints the length of the process zone and the size of the elements: there should be at least four elements in this length

- **Constitutive laws**:
    * *Isotropic laws (Plane strain, plane stress and 3D)*
    * *Fibre sections*: `FiberSectionConstitutiveLaw` (3D) and `FiberSectionConstitutiveLaw2D` integrate any uniaxial law in the fibres of a section, for the Timoshenko and the force based beams. `"section"` has `"patches"` (`rectangle`, `quadrilateral` and `circle`), `"bars"` and `"fibers"`, in the local axes y and z of the beam, each one with the `properties_id` of one of the sub properties. The shear and the torsion are elastic. See `tests/test_fiber_sections.py` and `ConstitutiveLawsApplication/tests/fiber_section_frame`
    * *The ones available in [`ConstitutiveLawsApplication`](https://github.com/KratosMultiphysics/Kratos/blob/master/applications/ConstitutiveLawsApplication/README.md)*

- **Adjoint Sensitivity Analysis**:
    * *This feature provides the framework to compute sensitivities of structural responses (e.g. displacements, strain energy or stresses) with respect to different types of design variables (e.g. nodal coordinates, material or cross-sectional properties or load intensity) with the adjoint approach*

- **Strategies**:
    * *Formfinding strategies*
    * *Eigensolver strategy*
    * *Harmonic analysis strategies*

- **Schemes**:
    * *Relaxation scheme*
    * *Eigen solver scheme*

- **Convergence criteria**:
    * *For displacement and other *DoF**
    * *For displacement and rotation*
    * *With physical references*: `"convergence_criterion" : "reference_residual_criterion"` compares the residual of each degree of freedom with the force of a stress (or moment) given in `"reference_residual_settings"`, for example `{"tolerance" : 1e-3, "variables" : {"DISPLACEMENT" : {"reference_stress" : 1e6}, "ROTATION" : {"reference_stress" : 1e6}}}`. The accepted error does not depend on the first residual of the step
    * *Events*: `"iteration_monitor_settings"` stops the iterations early if the trend of the residual needs more than the maximum, if it grows or stagnates, or if a law does not converge

- **Control of the solution**:
    * *Automatic steps*: `structural_mechanics_load_stepping_analysis` with `"step_controller_settings" : {"type" : "event_step_controller"}` repeats the failed steps with a smaller size, and keeps the increment of any variable near a target with `"limits"`, for example `{"variable" : "INELASTIC_STRAIN_RATIO", "location" : "integration_points", "target" : 0.02, "maximum" : 0.04}` for creep
    * *Path following*: `"solving_strategy_settings" : {"type" : "path_following", "advanced_settings" : {...}}` for limit points and snap-back. The loads of `"loads_variable_list"` in `"loads_sub_model_part_list"` are multiplied by the load factor (also prescribed movements, if the variable is a fixed degree of freedom), and the other ones are constant. The `"constraint"` gives the size of the step:
        * `{"type" : "arc_length", "load_scale" : 0.0, "variables" : []}`, the default one
        * `{"type" : "dof", "terms" : [{"model_part_name" : "a", "variable" : "DISPLACEMENT_Y", "weight" : 1.0}]}`: sum of the means of each model part, for example the opening of a crack
        * `{"type" : "dissipation"}`: the dissipated energy, for models that unload to the origin
        * `{"type" : "strain_increment"}` and `{"type" : "elastic_predictor"}`: the most loaded point has the given strain increment, or excess of the elastic predictor. The second one is available in some laws of the [`ConstitutiveLawsApplication`](../ConstitutiveLawsApplication/README.md)
        * With `"switch_dissipation"` the control changes to the dissipation when a step dissipates that energy. `"initial_step"` or `"initial_load_factor"` give the first size, which is adapted to the number of iterations. `"detect_critical_points" : true` tells the limit points and the bifurcations, and needs a symmetric matrix
    * *Inexact Newton*: `"adaptive_linear_tolerance_settings" : {"gamma" : 0.9}` adapts the tolerance of an AMGCL solver in each iteration

- **Utilities and processes**:
    * *A process to post-process eigenvalues*
    * *A *GiDIO* utility for eigen values*
    * *Process to compute the global mass of the system*
    * *Fatigue*: `fatigue_process` counts the cycles of any stress of the elements, or of a nodal variable, with the rainflow method, and gives the damage and the life. It has S-N curves (also with several slopes or a table), strain life curves with the rule of Neuber for notches, corrections of the mean stress, and linear or nonlinear accumulation, see `FatigueDamageModel`. `FatigueAnalysisUtility` also combines unit load cases or modes with load histories, and computes the largest safe amplitude of a vibration
    * *Multiaxial fatigue*: `multiaxial_fatigue_process` stores the stress tensors of an analysis, for loads that are not proportional or whose principal directions change. It has the criteria of Dang Van, Crossland, Matake and Findley (`FATIGUE_INDEX`, which is smaller than 1 without failure), and the life of Fatemi and Socie with the shear strains (`FATIGUE_DAMAGE`, `FATIGUE_LIFE`). `FATIGUE_PLANE_NORMAL` is the normal of the critical plane. The equations and the settings are in `MultiaxialFatigueCriterion`, which can be also used in Python for any history:

        ```python
        criterion = SMA.MultiaxialFatigueCriterion(KM.Parameters("""{"criterion": "dang_van", "tension_fatigue_limit": 320.0, "torsion_fatigue_limit": 200.0}"""))
        index, damage, normal = criterion.Calculate(stresses) # A row for each time, with xx, yy, zz, xy, yz and xz
        ```

    * *Rotating bodies*: `rotating_body_load_process` applies the centrifugal force, and the one of the angular acceleration, in the initial position for any element, or in the current position with its tangent matrix for solids (`RotatingBodyLoadCondition`), for large displacements and critical speeds
    * *Superelements*: the module `superelement` reduces a linear part of a structure to its interface and some modes (Craig and Bampton, or static condensation with zero modes). The `Superelement` element uses the matrices in static, dynamic, modal and nonlinear analyses, and `superelement_process` adds rotated copies from a file. Also cyclic symmetry (`CyclicSymmetry`: modes of a wheel from one sector), interfaces with different meshes (`TieInterfaces`) and modes of the interface (`ReduceInterface`)

        ```python
        from KratosMultiphysics.StructuralMechanicsApplication.superelement import SubstructureReduction
        reduction = SubstructureReduction(part_model_part, interface_node_ids, number_of_modes=20)
        superelement = reduction.part.AddToModelPart(structure_model_part)
        superelement.SetLoad(reduction.CalculateLoad())             # Loads inside of the part
        # ... after the analysis
        reduction.SetSolution(superelement.GetDisplacements())      # To see the displacements and stresses in the mesh of the part
        ```

    * *Limit analysis*: the module `limit_analysis` gives the collapse load of a rigid-plastic structure without its loading history, with an upper bound and an estimate of the lower one. It needs the elements `SmallDisplacementMixedUPThetaElement` and the laws `SmallStrainNortonHoff...Law` of `ConstitutiveLawsApplication`:

        ```python
        from KratosMultiphysics.StructuralMechanicsApplication.limit_analysis import LimitAnalysis
        results = LimitAnalysis(model_part, KM.Parameters("""{"loads_sub_model_part_list" : ["pressure"]}""")).Run()
        print(results[-1].upper_bound, results[-1].lower_estimate)
        ```
    * *Rotordynamics*: the module `rotor_dynamics` has `RotorModel`, shafts of beams with gyroscopic moments, discs, bearings with tables of the speed and damping that turns: Campbell diagram with the whirl of each mode, critical speeds, limit of stability and response to unbalances. `rotor_process` applies the same in the time, with any speed. Solids in a frame that turns are in `CalculateRotatingFrameModes` (Coriolis, centrifugal softening and prestress). A crack that opens and closes is the component `breathing_crack` of `DiscreteLaw` (ConstitutiveLawsApplication)

        ```python
        from KratosMultiphysics.StructuralMechanicsApplication.rotor_dynamics import RotorModel
        rotor = RotorModel(model_part, axis=(1.0, 0.0, 0.0))
        rotor.AddShaft()
        rotor.AddDisc(node_id, mass, diametral_inertia, polar_inertia)
        rotor.AddBearing(support_id, table=[[speed, kyy, kyz, kzy, kzz, cyy, cyz, czy, czz], ...])
        print(rotor.CalculateCampbell(speeds, number_of_modes=6).GetTable())
        critical_speeds, limit = rotor.FindCriticalSpeeds(maximum_speed), rotor.FindStabilityLimit(maximum_speed)
        ```

    * *Energy balance*: `energy_balance_process` writes the kinetic, internal, strain, dissipated, damping, external and contact energies of each step, and the residual, for any element
    * *Constants of beam sections*: `section_properties_solver` gives the area, inertias, torsion constant, shear centre, shear areas and warping constant of any section with one or several materials from a mesh of it, and its fibres
    * *Temperature of fibre sections*: `fiber_section_temperature_process` takes the temperature of the fibres from a thermal model of the section, or from a function
    * *Forces in sections*: `section_forces_process` gives the force and the moment that cross any section of a model with solids, shells and beams, in exact equilibrium with the loads, and `SectionForcesUtility` also the ones of each mode
    * *Design of reinforced concrete shells*: `reinforcement_design_process` gives the steel in two directions of each face and the transverse steel of any shell, in ultimate or service state, as the envelope of the steps or of combinations of load cases. Two methods: facets (Capra and Maury) and sandwich (EN 1992-2, Annex LL), see `ReinforcementDesignUtility`. `ConcreteSectionDesign` designs one section under axial force and bending
    * *Verification of reinforced concrete*: `reinforcement_verification_process` gives the margin of shells with known steel, `1 - |C - C0| / |C_Rd - C0|` in the worst facet, where the load goes from the permanent one `C0` to the one of each combination `C` and meets the interaction curve in `C_Rd`. It also checks the transverse shear. `concrete_beam_verification_process` does the same for beams and columns with axial force and biaxial bending, with any section made of fibres (`ConcreteSectionInteraction`). `LoadCombinationEnvelope` keeps the worst value of any function of the results in many combinations of load cases, which are formed in memory.
    * *Manufactured solutions*: the core module `manufactured_solutions` derives with SymPy the loads of a chosen displacement or temperature and measures the order of convergence of any solid element. See `tests/test_manufactured_solutions.py`
    * *Seismic tools*, in `python_scripts/seismic`: accelerograms (PEER and two-column files, filters, baseline correction, intensity measures), response spectra, and generation of records from a spectrum, from a density that changes in the time, or with wavelets on a real record. Also components with a given correlation and motions of several supports. `seismic_base_motion_process` applies the records with the relative or the absolute formulation
    * *Soil-structure interaction in the time domain*: `absorbing_boundary_process` puts viscous boundaries in the base and the sides of the soil (with springs, and with the reactions of a previous static stage), and `perfectly_matched_layer_process` a layer that also absorbs the oblique and the surface waves. `incident_wave_process` brings the earthquake in, through the absorbing boundaries or with the domain reduction method. The motion of the soil without structure is a plane wave P, SV or SH with any angle in a half-space, or the one of a column of layers (`seismic/free_field.py`)

        ```json
        {"python_module" : "absorbing_boundary_process", "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication", "Parameters" : {"model_part_name" : "Structure.Base"}},
        {"python_module" : "incident_wave_process", "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication", "Parameters" : {
            "model_part_name" : "Structure.Base",
            "motion"          : {"type" : "plane_wave", "wave_type" : "SV", "angle" : 15.0, "accelerograms" : {"W" : "record.txt"}, "motion" : "outcrop", "surface_point" : [0.0, 30.0, 0.0],
                                 "soil" : {"density" : 2000.0, "shear_velocity" : 300.0, "pressure_velocity" : 600.0}}}}
        ```

    * *Site response*: `seismic/site_response.py` takes an earthquake through the layers of a soil with the equivalent linear method, from the bedrock to the surface or the other way, with curves for the modulus and the damping, and optionally the water pressure of the sands. The final materials can go to a model and to its absorbing boundaries

        ```python
        from KratosMultiphysics.StructuralMechanicsApplication.seismic.site_response import EquivalentLinearColumn, SoilCurves, SoilLayer
        column = EquivalentLinearColumn([SoilLayer(20.0, soil, SoilCurves.Darendeli(plasticity_index=15.0, mean_stress=1.0e5))], bedrock, maximum_thickness=1.0)
        column.Run(record)
        surface = column.CalculateMotion()
        column.ApplyToModelPart(model_part, surface_level=0.0, rayleigh_frequencies=(2.0, 8.0))
        ```

    * *Floor spectra*: `floor_spectrum_process` writes the spectra of the acceleration of a node, with broadening and smoothing. If the equipment is a fixed mass in the model, its interaction with the floor is added with `seismic/floor_spectra.py`

    * *Fragility curves*: `seismic/fragility.py` fits the probability of failure against the intensity of the earthquake, from the failures (`FitLikelihood`) or from the responses (`FitRegression`), with the band of a bootstrap. `FragilityStudy` runs the analyses in several processes, can continue a study that stopped, and asks what to do with the runs that do not converge:

        ```python
        from KratosMultiphysics.StructuralMechanicsApplication.seismic.fragility import FragilityStudy, SampleParameters
        parameters = SampleParameters({"young_modulus": (30.0e9, 0.2), "damping": (0.05, 0.3)}, 200)
        samples = [{"intensity": intensities[i], "record": i, **values} for i, values in enumerate(parameters)]
        study = FragilityStudy(run_analysis, samples, limit=0.02, file_name="runs.txt", number_of_processes=8, not_converged="failure").Run()
        curve = study.FitLikelihood(bootstrap=500)
        print(curve.median, curve.deviation, curve.CalculateBand([0.5, 1.0]), curve.CalculateSafeIntensity())
        ```

    * *Liquid tanks*: `tank_seismic_pressure_process` applies the pressures equivalent to an earthquake in an anchored cylindrical tank (rigid and flexible impulsive, convective, vertical and breathing), and gives the height of the waves, the base shear and the overturning moments. The frequencies of the tank with the liquid are data.

    * *Comparison with measurements*: `modal_correlation.py` has the modal assurance criterion (MAC) and the pairs of modes, the expansion of a few measured points to all the dofs with its error, and the identification of harmonic forces from the response. The reading of measured modes and the updating of the properties are in `SystemIdentificationApplication`

    * *Response spectrum analysis*: `response_spectrum_process` runs after an eigenvalue analysis, with the spectra of EN 1998-1, ASCE 7 or tables. It has the rules SRSS, CQC, absolute sum, double sum, ten percent, grouping and Gupta for the modes, the missing mass, the quadratic and Newmark rules for the directions, several supports with different motions, results with sign, and the steel of concrete shells with the simultaneous forces. Each mode gives its displacements, reactions, accelerations or any linear result of the elements before the combination. See `python_scripts/seismic/response_spectrum_analysis.py`
    * *Complex modes*: with concentrated dampers, or materials of different damping, the modes of `(l^2 M + l C + K) x = 0` are complex. `complex_modes.ComplexModes` computes them with the complete sparse matrices (`Compute`, which uses the `QuadraticEigenvalueSolver` of the *LinearSolversApplication*) or in the space of the real modes (`Project`), and gives frequencies, damping ratios, phases, free and harmonic responses, and files with the animation of a mode. `complex_modes_process` does it at the end of an analysis. The matrices can be not symmetric, and then the left modes are also computed
    * *Fast sweeps of frequencies and parameters*: `reduced_frequency_sweep` solves the complete problem only for the few frequencies, moduli, etc. with the largest residual, and the other ones in the space of these solutions, with an estimation of the error. 500 frequencies need 13 complete solutions in a cantilever with 8 resonances
    * *Soil-structure interaction in time with an impedance of the ground*: `soil_impedance_process` puts under the foundation a stiffness that depends on the frequency, with the convolution quadrature, in an analysis where the structure can slide, lift or crack. The impedance is a function, a file of a boundary element code or a rigid disk on a half-space. The weight goes in a static stage
    * *Hysteretic and viscoelastic damping*: the materials can have a `LOSS_FACTOR`, constant or in a table with the `FREQUENCY` (Hz), and a table of the storage modulus (`YOUNG_MODULUS` with `FREQUENCY`). The direct harmonic analysis uses them, and `"reassemble_matrices" : false` computes the matrices only once. `viscoelastic_damping.py` has the models of the modulus (Prony series, fractional Zener model and temperature shift, with their fits), the estimation of the modal damping with the strain energy, and the modes of the nonlinear eigenvalue problem, where the modulus of each mode is the one of its frequency
    * *Random vibration*: `random_vibration.py` computes the stationary response to loads known by their spectral density, with the modes: forces with any coherence between them (e.g. the one of the wind) and accelerations of the base. It gives the densities and the moments of any result, peak factors, the quadratic mean of the von Mises stress, and the fatigue damage of Dirlik or of a narrow band. Inside, the densities are one-sided and per Hz, and the input can have any convention (`"sides"`, `"unit"`). There are tables for wind (Davenport, Kaimal, von Karman) and roads (ISO 8608). `random_vibration_process` does it at the end of an eigenvalue analysis
    * *Integration in time with controlled dissipation*: `"scheme_type"` of the implicit dynamic solver can be `"generalized_alpha"` or `"hht"` (`"spectral_radius"`: 1 does not dissipate the high frequencies, and 0 removes them), or `"tr_bdf2"` (each `"time_step"` is made by two steps, and with a `"tolerance"` in `"adaptive_time_step_settings"` the size follows the estimated error). They are in `StructuralDynamicsScheme` and also update the angular velocities and accelerations. In the generalised-alpha method, `ACCELERATION` is the one of the time `t - (af - am) dt`
    * *Modal damping in transient analyses*: with the file of `modal_basis_process` in `"modal_damping_settings"` each mode has its own damping ratio (`"damping_ratios"`), and the rigid motions are not braked. The Rayleigh damping is then only for the rest of the motion. The matrix is never assembled, see `ModalDampingBuilderAndSolver` and `modal_damping.SetModalDamping`. It needs one of the schemes of the previous point
    * *Transient analysis on a modal basis*: `modal_transient_process` runs after an eigenvalue analysis, with accelerations of the base, loads, and local nonlinear forces in `"connections"`: shocks in a plane or a hole with friction and wear, `C |v|^a` dampers and the Zener model. The static modes of their nodes are added to the basis. The integrators are an exact one for linear problems, Runge-Kutta 5(4) with error control, and an implicit one for very stiff connections. The results are the histories of nodes and connections, and the contacts with their impulse, duration and work. `modal_transient_analysis.ModalTransientAnalysis` also rebuilds the fields of any time
    * *Prestressing tendons*: `prestressing_tendon_process` meshes a tendon from its points (polyline, spline or parabolas), ties it to the solids or shells around it, calculates the losses by friction, wobble and slip of the anchorages with one or two jacks, and tensions it in stages without a false elastic loss. The elastic losses, creep and shrinkage come from the model, and the relaxation from `UniaxialPrestressingSteelLaw`. The unbonded tendons (`"bonded" : false`) use `UnbondedTendonElement2D3N` or `3D3N`, which slide with friction in their sheath and need the line search of the documentation of the process. `EmbeddedEntityUtility` finds the host elements of any points and ties them
    * *Junctions of solids, shells and beams*: `structural_junction_process` joins a beam to a face of a solid, to the edges of shells (web and flanges of a profile) or to an area of a slab, and the edge of a shell to a solid, also if the meshes do not match. The conditions are integrals in the section, so its warping and the contraction of Poisson are free and there are no local stresses. With `"large_rotations"` it updates the constraints in each step
    * *Piles, anchors, rock bolts and dowels*: `embedded_beam_process` puts a beam or truss inside of solids (2D or 3D, also the ones of the `GeoMechanicsApplication`), without matching meshes, with `EmbeddedBeamInterfaceElement`. The laws `PileShaftInterface3DLaw` and `PileTipInterface3DLaw` of the `ConstitutiveLawsApplication` give the slip and the limits of the shaft and the base. It ties the heads to a cap or raft, and installs the piles without forces in an already deformed ground. Without `"radius"` the stiffness depends on the mesh of the ground: in a uniform one the displacement is 10 % low with elements of one diameter, 35 % low with 2 diameters, 15 % high with half a diameter, and it grows without limit for smaller ones. With the radius it converges (7 % low with half a diameter and 2 % with a quarter). In both cases elements larger than one diameter are too stiff
    * *Connections, bearings, isolators, stops and dampers*: `DiscreteElement3D2N` between two nodes, and `DiscreteElement3D1N` between a node and the ground, with a law of the relative displacements and rotations (`DiscreteLaw` of the `ConstitutiveLawsApplication`) and/or stiffness, damping and mass matrices, with local axes and rigid arms. `LargeRotationDiscreteElement3D2N` and `3D1N` turn with the nodes
    * *Stresses in the walls of pressure vessels*: `stress_categorization_process` divides the stresses of lines through the walls in membrane, bending and peak, with the limits of the primary loads that the user declares, the ranges, the limit of Bree and the usage of fatigue with pairs of events and the factor `K_e`. Also in Python: `stress_linearization` and `fatigue_usage`. The limits and curves of the codes are data of the user
    * *Homogenisation of periodic cells*: `PeriodicCellHomogenization` gives the equivalent stiffness, thermal expansion, conductivity and density of a 2D or 3D cell, with voids (and the pressure in them) or several materials, and the 8x8 stiffness of a plate with a periodic cell, with its transverse shear. The opposite faces need the same mesh, and it can use one eighth of a symmetric cell. `WriteMaterials` makes the JSON of the materials of the coarse model, with tables in temperature, for the laws `HomogenizedElastic2DLaw`, `HomogenizedElastic3DLaw` and `HomogenizedElasticShellLaw` (the last one for the `MITCThickShellElement3D4N` and `CSDSG3ThickShellElement3D3N` elements; its axes are the local ones of the element). `local_field_recovery_process` gives the displacements and stresses of the cell in a point of the coarse model. They are not valid at less than one cell from edges, supports and point loads
    * *Stability of the equilibrium*: `stability_check_process` counts the unstable modes of the converged steps with one factorisation, and gives the buckling factors with the current tangent (also plastic) and the mode. It can stop the analysis, cut the steps until the critical point (`StructuralMechanicsLoadSteppingAnalysis` with `"step_controller_settings" : {"type" : "event_step_controller"}`) or add the mode to the next step to follow the other branch. The formulation is `"small_displacements"` for the elements with linear kinematics, which adds the geometric stiffness of solids, bars, beams and shells, or `"large_displacements"`. It needs a symmetric stiffness, and it warns otherwise
    * *Cracks*: `compute_energy_release_rate_process` gives the energy release rate (or the `J` integral), the stress intensity factors and the T-stress along a crack front in 2D, axisymmetric and 3D models, from the results of any solid element. It has body forces, inertia, temperature and loads in the lips. See `CrackFrontUtility`, which also gives the intensity factors of vibration modes, and moves the nodes of quadratic elements to the quarter points. With `"initial_state_time"` the result does not depend on the ring when there is residual stress or plastic strain before the crack (welds): `crack_release_process` holds the lips until that time and opens them little by little
    * *Shear bands of soils and rocks*: `micro_dilation_process` adds `MicroDilationElement` to solids of second order, of this application or the U-Pw of `GeoMechanicsApplication`, with any law. It gives a stiffness to the gradient of the volumetric strain, so the bands of dilatant materials with softening have a width that does not depend on the mesh. `micro_dilation` gives the coefficient for the width wanted. It does not act if the material does not change its volume, and the process warns about it
    * *Fracture with a phase field*: the solver `"solver_type" : "phase_field_fracture"` starts, grows, divides and joins cracks without following their surface, in 2D and 3D, static or dynamic (`"mechanical_solver_type" : "implicit_dynamic"` or `"explicit_dynamic"`). The models are `PF_CZM` (by default: the strength and the softening are parameters of the material, and they do not depend on the length scale), `AT1` and `AT2`. The material is one of the `SmallStrainPhaseField...Law` of the `ConstitutiveLawsApplication`. The elements must be smaller than half of the length scale in the cracks: `PhaseFieldFractureAnalysis` refines the meshes of triangles and tetrahedra where the crack grows, during the analysis. With `PF_CZM` there is a maximum for the length scale, which is checked

        ```json
        "solver_type"          : "phase_field_fracture",
        "phase_field_settings" : {
            "model"            : "PF_CZM",
            "length_scale"     : 0.02,
            "irreversibility"  : "history_field",
            "mesh_refinement"  : {"target_size" : 0.01}
        }
        ```

    * *Position and opening of the cracks of a damage or phase field*: `crack_path_extraction_process` writes the lines with the largest values and `CRACK_OPENING` in a model part and in a JSON file, in 2D and in planes of a 3D model

        ```json
        {"python_module" : "crack_path_extraction_process", "kratos_module" : "KratosMultiphysics.StructuralMechanicsApplication", "Parameters" : {
            "model_part_name"     : "Structure",
            "variable_name"       : "CRACK_PHASE_FIELD",
            "variable_location"   : "node_historical",
            "extraction_settings" : {"smoothing_length" : 0.02}, "output_file_name" : "cracks"}}
        ```

    * *Growth of cracks with fatigue*: `FatigueCrackGrowth`, in `fatigue_crack_growth.py`, extends cracks with any path in 2D and 3D, with the laws of Paris, Walker or Forman. The crack has its own mesh, and in each step it is inserted in the mesh without crack of a usual static analysis, which is refined near the front. It can be stopped and continued. `CrackInsertionUtility` inserts the crack, and can also be used alone:

        ```python
        from KratosMultiphysics.StructuralMechanicsApplication.fatigue_crack_growth import FatigueCrackGrowth
        growth = FatigueCrackGrowth({
            "project_parameters" : "ProjectParameters.json",
            "crack"              : {"type" : "ellipse", "center" : [0, 0, 0], "normal" : [0, 0, 1], "semi_axes" : [2.0, 1.0]},
            "growth_law"         : {"type" : "paris", "coefficient" : 1.0e-12, "exponent" : 3.0, "load_ratio" : 0.1, "fracture_toughness" : 2500.0},
            "maximum_increment"  : 0.5,
            "number_of_steps"    : 20,
            "restart_file"       : "growth.json"
        })
        print(growth.Run(), growth.cycles)
        ```
    * *Local approach to fracture*: `local_approach_fracture_process` gives the probability of cleavage (Beremin and Bordet), the growth of voids (Rice and Tracey) and the energy criterion for notches from the results of an elastoplastic analysis. `weibull_parameters_fit` fits the Weibull parameters to tests
    * *Process to identify the neighbours in a prismatic mesh*
    * *Process to transform a pure shell mesh (local dimension equal to 2), to solid-shell mesh (pure 3D mesh)*

- **+100 Python unittest, including Validation tests, and several cpp tests**

## Examples:

Examples can be found [here](https://github.com/KratosMultiphysics/Examples/tree/master/structural_mechanics).

### Prestressed modes of a solid

Run a nonlinear static analysis with a solid element that includes geometric stiffness, such as `TotalLagrangianElement3D4N`.
Keep `move_mesh_flag` set to `true` so that the element sees the deformed geometry. For the `eigen_value` analysis,
reuse the same `Model` and `model_part_name`, set `model_import_settings.input_type` to
`"use_input_model_part"`, and retain the displacement constraints. With `LinearElastic3DLaw`, the total Lagrangian
element uses the static deformation to compute the stress contribution to the tangent. The stiffness of
`SmallDisplacementElement3D4N` with this law stays constant even when the static solve is nonlinear.

The [rotating tetrahedron test](tests/test_eigen_solver_with_prestress.py) compares the first transverse frequency
with and without a centrifugal preload. It requires `LinearSolversApplication`. The acceleration is prescribed at the
reference coordinates, so the example excludes spin softening and gyroscopic effects.
