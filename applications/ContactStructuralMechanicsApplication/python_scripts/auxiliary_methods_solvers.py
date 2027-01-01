# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA
from KratosMultiphysics import python_linear_solver_factory

# Import sys
import sys

def  AuxiliaryContactSettings():
    contact_settings = KM.Parameters("""
    {
        "contact_settings" :
        {
            "mortar_type"                                             : "",
            "condn_convergence_criterion"                             : false,
            "fancy_convergence_criterion"                             : true,
            "print_convergence_criterion"                             : false,
            "ensure_contact"                                          : false,
            "frictional_decomposed"                                   : true,
            "correct_friction_direction"                              : false,
            "compute_dynamic_factor"                                  : false,
            "gidio_debug"                                             : false,
            "adaptative_strategy"                                     : false,
            "split_factor"                                            : 10.0,
            "max_number_splits"                                       : 3,
            "inner_loop_iterations"                                   : 5,
            "inner_loop_adaptive"                                     : false,
            "rotation_relative_tolerance"                             : 1.0e-4,
            "rotation_absolute_tolerance"                             : 1.0e-9,
            "rotation_residual_relative_tolerance"                    : 1.0e-4,
            "rotation_residual_absolute_tolerance"                    : 1.0e-9,
            "contact_displacement_relative_tolerance"                 : 1.0e-4,
            "contact_displacement_absolute_tolerance"                 : 1.0e-9,
            "contact_residual_relative_tolerance"                     : 1.0e-4,
            "contact_residual_absolute_tolerance"                     : 1.0e-9,
            "frictional_stick_contact_displacement_relative_tolerance": 1.0e-4,
            "frictional_stick_contact_displacement_absolute_tolerance": 1.0e-9,
            "frictional_stick_contact_residual_relative_tolerance"    : 1.0e-4,
            "frictional_stick_contact_residual_absolute_tolerance"    : 1.0e-9,
            "frictional_slip_contact_displacement_relative_tolerance" : 1.0e-4,
            "frictional_slip_contact_displacement_absolute_tolerance" : 1.0e-9,
            "frictional_slip_contact_residual_relative_tolerance"     : 1.0e-4,
            "frictional_slip_contact_residual_absolute_tolerance"     : 1.0e-9,
            "ratio_normal_tangent_threshold"                          : 1.0e-4,
            "silent_strategy"                                         : true,
            "simplified_semi_smooth_newton"                           : false,
            "rescale_linear_solver"                                   : false,
            "use_mixed_ulm_solver"                                    : true,
            "fallback_if_dual_lm_not_valid"                           : true,
            "active_set_anti_cycling" :
            {
                "active"                         : false,
                "window"                         : 3
            },
            "uzawa_settings" :
            {
                "active"                         : false,
                "max_outer_iterations"           : 25,
                "multiplier_relative_tolerance"  : 1.0e-4,
                "penetration_relative_tolerance" : 1.0e-3,
                "inexact_inner_solve"            : false,
                "adaptive_penalty"               : false,
                "penalty_growth_factor"          : 10.0,
                "max_penalty_factor"             : 1.0e3,
                "acceleration"                   : "none",
                "echo_level"                     : 1
            },
            "mixed_ulm_solver_parameters" :
            {
                "solver_type"                    : "mixed_ulm_linear_solver",
                "tolerance"                      : 1.0e-6,
                "max_iteration_number"           : 200,
                "echo_level"                     : 0,
                "check_dual_lm_condensation"     : true,
                "dual_lm_zero_row_tolerance"     : 1.0e-12,
                "dual_lm_off_node_tolerance" : 1.0e-6
            }
        }
    }
    """)

    return contact_settings

def  AuxiliaryMPCContactSettings():
    contact_settings = KM.Parameters("""
    {
        "mpc_contact_settings" :
        {
            "contact_type"                  : "Frictionless",
            "simplified_semi_smooth_newton" : false,
            "inner_loop_iterations"         : 10,
            "update_each_nl_iteration"      : false,
            "enforce_ntn"                   : false
        }
    }
    """)

    return contact_settings

def  AuxiliaryExplicitContactSettings():
    contact_settings = KM.Parameters("""
    {
        "contact_settings" :
        {
            "mortar_type"                                       : "",
            "compute_dynamic_factor"                            : true,
            "ensure_contact"                                    : false,
            "silent_strategy"                                   : false,
            "delta_time_factor_for_contact"                     : 5.0e-1
        }
    }
    """)

    return contact_settings

def  AuxiliarySetSettings(settings, contact_settings):
    # NOTE: The frictional conditions used to read DISPLACEMENT at buffer position 2 (previous increment) to build the
    # previous configuration of the non-objective slip, which required a buffer size of 3. The previous configuration is
    # now taken directly from buffer position 1, so the default buffer size of 2 is enough for every mortar_type
    return settings

def  AuxiliaryCheckUzawaSettings(settings, contact_settings):
    """Checks that the Uzawa outer loop, if active, is used with a compatible configuration"""
    if not contact_settings["uzawa_settings"]["active"].GetBool():
        return

    mortar_type = contact_settings["mortar_type"].GetString()
    if mortar_type not in ("PenaltyContactFrictionless", "PenaltyContactFrictional"):
        raise ValueError(f'"uzawa_settings" is only available for "mortar_type": "PenaltyContactFrictionless" or "PenaltyContactFrictional". Current: "{mortar_type}"')
    if settings["analysis_type"].GetString() != "non_linear":
        raise ValueError('"uzawa_settings" requires "analysis_type": "non_linear"')
    strategy_type = settings["solving_strategy_settings"]["type"].GetString()
    if strategy_type != "newton_raphson":
        raise ValueError(f'"uzawa_settings" is only available for the "newton_raphson" solving strategy. Current: "{strategy_type}"')
    convergence_criterion = settings["convergence_criterion"].GetString()
    if not convergence_criterion.startswith("contact_"): # The other criteria do not update the active set
        raise ValueError(f'"uzawa_settings" requires one of the "contact_*" convergence criteria. Current: "{convergence_criterion}"')
    if contact_settings["simplified_semi_smooth_newton"].GetBool():
        raise ValueError('"uzawa_settings" is not compatible with "simplified_semi_smooth_newton"')

def  AuxiliaryCheckAntiCyclingSettings(contact_settings):
    """Checks that the detection of the cycling of the active set, if active, is used with a compatible configuration"""
    anti_cycling_settings = contact_settings["active_set_anti_cycling"]
    if not anti_cycling_settings["active"].GetBool():
        return

    mortar_type = contact_settings["mortar_type"].GetString()
    if not mortar_type.startswith(("ALMContact", "PenaltyContact")):
        raise ValueError(f'"active_set_anti_cycling" is only available for the ALM and penalty formulations. Current "mortar_type": "{mortar_type}"')
    if contact_settings["simplified_semi_smooth_newton"].GetBool(): # The active set is already constant
        raise ValueError('"active_set_anti_cycling" is not compatible with "simplified_semi_smooth_newton"')
    if anti_cycling_settings["window"].GetInt() < 2: # The last set is always different, so the shortest cycle has two sets
        raise ValueError('The "window" of "active_set_anti_cycling" must be at least 2')

def  AuxiliaryCheckFrictionDirectionSettings(settings, contact_settings):
    """Checks that the correction of the direction of the friction, if active, is used with a compatible configuration"""
    if not contact_settings["correct_friction_direction"].GetBool():
        return

    mortar_type = contact_settings["mortar_type"].GetString()
    if mortar_type != "ALMContactFrictional": # The other formulations take the direction from the slip
        raise ValueError(f'"correct_friction_direction" is only available for "mortar_type": "ALMContactFrictional". Current: "{mortar_type}"')
    convergence_criterion = settings["convergence_criterion"].GetString()
    if not convergence_criterion.startswith("contact_"): # The other criteria do not check the direction
        raise ValueError(f'"correct_friction_direction" requires one of the "contact_*" convergence criteria. Current: "{convergence_criterion}"')

def  AuxiliaryCheckPenaltyFriction(contact_settings):
    """Warns if the frictional penalty formulation is used without the Uzawa outer loop, as its friction is almost zero"""
    mortar_type = contact_settings["mortar_type"].GetString()
    if "PenaltyContactFrictional" not in mortar_type:
        return
    if contact_settings.Has("uzawa_settings") and contact_settings["uzawa_settings"]["active"].GetBool(): # Not available in the explicit solver
        return

    KM.Logger.PrintWarning("PENALTY FRICTION", f'The friction force of "mortar_type": "{mortar_type}" is much smaller than the one of the Coulomb law, and it can have the direction of the motion. Use "PenaltyContactFrictional" with "uzawa_settings" active, or the ALM formulation')

def  AuxiliaryMPCSetSettings(settings, contact_settings):
    # Setting the parameters
    if not settings["compute_reactions"].GetBool():
        KM.Logger.PrintInfo("Compute reactions", "Storage must be cleared each step. Switching to True")
        settings["compute_reactions"].SetBool(True)

    return settings

def  AuxiliaryValidateSettings(solver):
    default_settings = solver.GetDefaultParameters()
    default_settings.RecursivelyAddMissingParameters(solver.settings)
    solver.settings.RecursivelyValidateAndAssignDefaults(default_settings)

    # Common settings
    if not solver.settings["clear_storage"].GetBool():
        KM.Logger.PrintInfo("Clear storage", "Storage must be cleared each step. Switching to True")
        solver.settings["clear_storage"].SetBool(True)
    if not solver.settings["reform_dofs_at_each_step"].GetBool():
        KM.Logger.PrintInfo("Reform DoFs", "DoF must be reformed each time step. Switching to True")
        solver.settings["reform_dofs_at_each_step"].SetBool(True)

def  AuxiliaryAddUzawaVariables(main_model_part, contact_settings):
    # The variable is only added if required, as its presence is what activates the additional terms of the conditions
    if contact_settings["uzawa_settings"]["active"].GetBool():
        main_model_part.AddNodalSolutionStepVariable(CSMA.UZAWA_NORMAL_MULTIPLIER) # Add stored normal multiplier
        if contact_settings["mortar_type"].GetString() == "PenaltyContactFrictional":
            main_model_part.AddNodalSolutionStepVariable(CSMA.UZAWA_TANGENT_MULTIPLIER) # Add stored tangent multiplier

def  AuxiliaryAddVariables(main_model_part, mortar_type = ""):
    if mortar_type != "":
        main_model_part.AddNodalSolutionStepVariable(KM.NORMAL)  # Add normal
        main_model_part.AddNodalSolutionStepVariable(KM.NODAL_H) # Add nodal size variable
        if mortar_type == "PenaltyContactFrictionless":
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_GAP)                         # Add normal contact gap
        elif "PenaltyContactFrictional" in mortar_type:
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_GAP)                         # Add normal contact gap
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_SLIP)                        # Add contact slip
        elif mortar_type == "ALMContactFrictionless":
            main_model_part.AddNodalSolutionStepVariable(CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) # Add normal contact stress
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_GAP)                         # Add normal contact gap
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_SCALAR_RESIDUAL)             # Add scalar LM residual
        elif mortar_type == "ALMContactFrictionlessComponents":
            main_model_part.AddNodalSolutionStepVariable(KM.VECTOR_LAGRANGE_MULTIPLIER)             # Add normal contact stress
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_GAP)                         # Add normal contact gap
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_VECTOR_RESIDUAL)             # Add vector LM residual
        elif "ALMContactFrictional" in mortar_type:
            main_model_part.AddNodalSolutionStepVariable(KM.VECTOR_LAGRANGE_MULTIPLIER)             # Add normal contact stress
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_GAP)                         # Add normal contact gap
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_SLIP)                        # Add contact slip
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_VECTOR_RESIDUAL)             # Add vector LM residual
        elif mortar_type == "ScalarMeshTying":
            main_model_part.AddNodalSolutionStepVariable(KM.SCALAR_LAGRANGE_MULTIPLIER)             # Add scalar LM
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_SCALAR_RESIDUAL)             # Add scalar LM residual
        elif mortar_type == "ComponentsMeshTying":
            main_model_part.AddNodalSolutionStepVariable(KM.VECTOR_LAGRANGE_MULTIPLIER)             # Add vector LM
            main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_VECTOR_RESIDUAL)             # Add vector LM residual

def  AuxiliaryMPCAddVariables(main_model_part, contact_type = ""):
    main_model_part.AddNodalSolutionStepVariable(KM.NORMAL)  # Add normal
    main_model_part.AddNodalSolutionStepVariable(KM.NODAL_H) # Add nodal size variable
    main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_GAP)  # Add normal contact gap
    if contact_type == "Frictional":
        main_model_part.AddNodalSolutionStepVariable(CSMA.WEIGHTED_SLIP) # Add contact slip

def  AuxiliaryAddDofs(main_model_part, mortar_type = ""):
    if mortar_type == "ALMContactFrictionless":                                                      # TODO Remove WEIGHTED_SCALAR_RESIDUAL in case of check for reaction is defined
        KM.VariableUtils().AddDof(CSMA.LAGRANGE_MULTIPLIER_CONTACT_PRESSURE, CSMA.WEIGHTED_SCALAR_RESIDUAL, main_model_part)
    elif "ALMContactFrictional" in mortar_type or mortar_type == "ALMContactFrictionlessComponents": # TODO Remove WEIGHTED_VECTOR_RESIDUAL in case of check for reaction is defined
        KM.VariableUtils().AddDof(KM.VECTOR_LAGRANGE_MULTIPLIER_X, CSMA.WEIGHTED_VECTOR_RESIDUAL_X, main_model_part)
        KM.VariableUtils().AddDof(KM.VECTOR_LAGRANGE_MULTIPLIER_Y, CSMA.WEIGHTED_VECTOR_RESIDUAL_Y, main_model_part)
        KM.VariableUtils().AddDof(KM.VECTOR_LAGRANGE_MULTIPLIER_Z, CSMA.WEIGHTED_VECTOR_RESIDUAL_Z, main_model_part)
    elif mortar_type == "ScalarMeshTying":
        KM.VariableUtils().AddDof(KM.SCALAR_LAGRANGE_MULTIPLIER,CSMA.WEIGHTED_SCALAR_RESIDUAL, main_model_part)
    elif mortar_type == "ComponentsMeshTying":
        KM.VariableUtils().AddDof(KM.VECTOR_LAGRANGE_MULTIPLIER_X, CSMA.WEIGHTED_VECTOR_RESIDUAL_X, main_model_part)
        KM.VariableUtils().AddDof(KM.VECTOR_LAGRANGE_MULTIPLIER_Y, CSMA.WEIGHTED_VECTOR_RESIDUAL_Y, main_model_part)
        KM.VariableUtils().AddDof(KM.VECTOR_LAGRANGE_MULTIPLIER_Z, CSMA.WEIGHTED_VECTOR_RESIDUAL_Z, main_model_part)

def  AuxiliarySolve(mechanical_solution_strategy):
    # The steps of the solve are Initialize(), InitializeSolutionStep(), Predict(), SolveSolutionStep(), FinalizeSolutionStep()
    mechanical_solution_strategy.Solve()
    # mechanical_solution_strategy.Initialize()
    # mechanical_solution_strategy.InitializeSolutionStep()
    # mechanical_solution_strategy.SolveSolutionStep()
    # mechanical_solution_strategy.FinalizeSolutionStep()

def  AuxiliaryComputeDeltaTime(main_model_part, computing_model_part, settings, contact_settings):
    if settings["time_stepping"].Has("time_step"):
        delta_time = settings["time_stepping"]["time_step"].GetDouble()
        if contact_settings.Has("inner_loop_adaptive"):
            if contact_settings["inner_loop_adaptive"].GetBool():
                process_info = computing_model_part.ProcessInfo
                if process_info.Has(CSMA.INNER_LOOP_ITERATION):
                    inner_iterations = process_info[CSMA.INNER_LOOP_ITERATION]
                    if inner_iterations > 1:
                        delta_time = delta_time/float(inner_iterations)
                        KM.Logger.PrintInfo("::[Contact Mechanical Static Solver]:: ", "Advancing with a reduced delta time of ", delta_time)
        return delta_time
    elif settings["time_stepping"].Has("time_step_table"):
        current_time = main_model_part.ProcessInfo[KM.TIME]
        time_step_table = settings["time_stepping"]["time_step_table"].GetMatrix()
        tb = KM.PiecewiseLinearTable()
        for interval in range(time_step_table.Size1()):
            tb.AddRow(time_step_table[interval, 0], time_step_table[interval, 1])
        return tb.GetValue(current_time)
    elif settings["time_stepping"].Has("time_step_intervals"):
        KM.Logger.PrintWarning("::[Contact Mechanical Static Solver]:: ", "Legacy way to consider time stepping by intervals. Use time_step_table instead")
        current_time = main_model_part.ProcessInfo[KM.TIME]
        for key in settings["time_stepping"]["time_step_intervals"].keys():
            interval_settings = settings["time_stepping"]["time_step_intervals"][key]
            interval = KM.IntervalUtility(interval_settings)

            # Getting the time step of the interval
            if interval.IsInInterval(current_time):
                return interval_settings["time_step"].GetDouble()
        # If we arrive here we raise an error because the intervals are not well defined
        raise Exception("::[Contact Mechanical Static Solver]:: Time stepping not well defined!")
    else:
        raise Exception("::[Contact Mechanical Static Solver]:: Time stepping not defined!")

def  AuxiliaryCreateConvergenceParameters(main_model_part, settings, contact_settings):
    # Create an auxiliary Kratos parameters object to store the convergence settings.
    if contact_settings["fancy_convergence_criterion"].GetBool():
        table = KM.TableStreamUtility()
        table.SetOnProcessInfo(main_model_part.ProcessInfo)

    conv_params = KM.Parameters("{}")
    
    parameter_list = ["convergence_criterion", "rotation_dofs", "echo_level", "displacement_relative_tolerance", "displacement_absolute_tolerance", "residual_relative_tolerance", "residual_absolute_tolerance"]
    conv_params.CopyValuesFromExistingParameters(settings, parameter_list)
    
    parameter_list = ["rotation_relative_tolerance", "rotation_absolute_tolerance", "rotation_residual_relative_tolerance", "rotation_residual_absolute_tolerance", "contact_displacement_relative_tolerance", "contact_displacement_absolute_tolerance", "contact_residual_relative_tolerance", "contact_residual_absolute_tolerance", "frictional_stick_contact_displacement_relative_tolerance", "frictional_stick_contact_displacement_absolute_tolerance", "frictional_stick_contact_residual_relative_tolerance", "frictional_stick_contact_residual_absolute_tolerance", "frictional_slip_contact_displacement_relative_tolerance", "frictional_slip_contact_displacement_absolute_tolerance", "frictional_slip_contact_residual_relative_tolerance", "frictional_slip_contact_residual_absolute_tolerance", "ratio_normal_tangent_threshold", "mortar_type", "condn_convergence_criterion", "print_convergence_criterion", "ensure_contact", "correct_friction_direction", "frictional_decomposed", "compute_dynamic_factor", "gidio_debug"]
    conv_params.CopyValuesFromExistingParameters(contact_settings, parameter_list)

    return conv_params

def  AuxiliaryCreateLinearSolver(main_model_part, settings, contact_settings, linear_solver_settings, linear_solver):
    if contact_settings["rescale_linear_solver"].GetBool():
        linear_solver = KM.ScalingSolver(linear_solver, False)
    mortar_type = contact_settings["mortar_type"].GetString()
    if "ALMContactFrictional" in mortar_type or mortar_type == "ALMContactFrictionlessComponents":
        if contact_settings["use_mixed_ulm_solver"].GetBool():
            KM.Logger.PrintInfo("::[Contact Mechanical Solver]:: ", "Using MixedULMLinearSolver, definition of ALM parameters recommended")
            name_mixed_solver = contact_settings["mixed_ulm_solver_parameters"]["solver_type"].GetString()
            if name_mixed_solver == "mixed_ulm_linear_solver":
                if settings.Has("linear_solver_settings"):
                    if settings["linear_solver_settings"].Has("solver_type"):
                        linear_solver_name = settings["linear_solver_settings"]["solver_type"].GetString()
                        if linear_solver_name == "amgcl" or linear_solver_name == "AMGCL" or linear_solver_name == "AMGCLSolver":
                            amgcl_param = KM.Parameters("""
                            {
                                "solver_type"                    : "amgcl",
                                "smoother_type"                  : "ilu0",
                                "krylov_type"                    : "lgmres",
                                "coarsening_type"                : "aggregation",
                                "max_iteration"                  : 100,
                                "provide_coordinates"            : false,
                                "gmres_krylov_space_dimension"   : 100,
                                "verbosity"                      : 1,
                                "tolerance"                      : 1e-6,
                                "scaling"                        : false,
                                "block_size"                     : 3,
                                "use_block_matrices_if_possible" : true,
                                "coarse_enough"                  : 1000,
                                "max_levels"                     : -1,
                                "post_sweeps"                    : 1,
                                "pre_sweeps"                     : 1,
                                "preconditioner_type"            : "amg",
                                "use_gpgpu"                      : false
                            }
                            """)
                            amgcl_param["block_size"].SetInt(main_model_part.ProcessInfo[KM.DOMAIN_SIZE])
                            linear_solver_settings.RecursivelyValidateAndAssignDefaults(amgcl_param)
                            linear_solver = KM.AMGCLSolver(linear_solver_settings)
                    mixed_ulm_solver = CSMA.MixedULMLinearSolver(linear_solver, contact_settings["mixed_ulm_solver_parameters"])
                    if not contact_settings["fallback_if_dual_lm_not_valid"].GetBool():
                        return mixed_ulm_solver
                    if not linear_solver_settings.Has("solver_type"):
                        KM.Logger.PrintWarning("::[Contact Mechanical Solver]:: ", "No solver_type defined in linear_solver_settings, cannot build the fallback solver. Using the MixedULMLinearSolver alone")
                        return mixed_ulm_solver
                    # The condensation performed by the MixedULMLinearSolver is only valid while the mortar
                    # operator D couples each slave node with its own Lagrange multiplier and with no other node,
                    # which stops being true when the mortar cut is too distorted to build the dual shape
                    # functions. In that case the solver reports failure and this wrapper re-solves the full,
                    # non-condensed system with a regular linear solver.
                    # NOTE: a fresh solver instance is required, linear_solver is already owned by mixed_ulm_solver
                    # as its displacement-block solver and is driven with block-sized matrices
                    fallback_solver = python_linear_solver_factory.ConstructSolver(linear_solver_settings)
                    if contact_settings["rescale_linear_solver"].GetBool():
                        fallback_solver = KM.ScalingSolver(fallback_solver, False)
                    # reset_solver_each_try is required: the active set changes between iterations, so a cut that
                    # is degenerate now may well be fine on the next solve
                    fallback_parameters = KM.Parameters("""
                    {
                        "solver_type"           : "fallback_linear_solver",
                        "reset_solver_each_try" : true
                    }
                    """)
                    return KM.FallbackLinearSolver([mixed_ulm_solver, fallback_solver], fallback_parameters)
                else:
                    return linear_solver
            else:
                KM.Logger.PrintInfo("::[Contact Mechanical Solver]:: ", "Mixed solver not available: " + name_mixed_solver + ". Using not mixed linear solver")
                return linear_solver
        else:
            return linear_solver
    else:
        return linear_solver

def  AuxiliaryPureSlipCheck(model_part):
    # Check if the properties have friction coefficient
    aux_sum_friction_coeff = sum(prop.GetValue(KM.FRICTION_COEFFICIENT) for prop in model_part.GetProperties() if prop.Has(KM.FRICTION_COEFFICIENT))
    # Check value
    return aux_sum_friction_coeff < sys.float_info.epsilon

def  AuxiliaryLineSearch(computing_model_part, mechanical_scheme, linear_solver, mechanical_convergence_criterion, builder_and_solver, settings, contact_settings, processes_list, post_process):
    newton_parameters = KM.Parameters("""{}""")
    return CSMA.LineSearchContactStrategy(computing_model_part,
                                            mechanical_scheme,
                                            linear_solver,
                                            mechanical_convergence_criterion,
                                            builder_and_solver,
                                            settings["max_iteration"].GetInt(),
                                            settings["compute_reactions"].GetBool(),
                                            settings["reform_dofs_at_each_step"].GetBool(),
                                            settings["move_mesh_flag"].GetBool(),
                                            newton_parameters
                                            )

def  AuxiliaryNewton(computing_model_part, mechanical_scheme, mechanical_convergence_criterion, builder_and_solver, settings, contact_settings, processes_list, post_process):
    newton_parameters = KM.Parameters("""{}""")
    parameter_list = ["adaptative_strategy", "split_factor", "max_number_splits", "inner_loop_iterations"]
    newton_parameters.CopyValuesFromExistingParameters(contact_settings, parameter_list)
    if contact_settings["uzawa_settings"]["active"].GetBool():
        return CSMA.ResidualBasedNewtonRaphsonUzawaContactStrategy(computing_model_part,
                                                                    mechanical_scheme,
                                                                    mechanical_convergence_criterion,
                                                                    builder_and_solver,
                                                                    settings["max_iteration"].GetInt(),
                                                                    settings["compute_reactions"].GetBool(),
                                                                    settings["reform_dofs_at_each_step"].GetBool(),
                                                                    settings["move_mesh_flag"].GetBool(),
                                                                    newton_parameters,
                                                                    contact_settings["uzawa_settings"],
                                                                    processes_list,
                                                                    post_process
                                                                    )
    return CSMA.ResidualBasedNewtonRaphsonContactStrategy(computing_model_part,
                                                            mechanical_scheme,
                                                            mechanical_convergence_criterion,
                                                            builder_and_solver,
                                                            settings["max_iteration"].GetInt(),
                                                            settings["compute_reactions"].GetBool(),
                                                            settings["reform_dofs_at_each_step"].GetBool(),
                                                            settings["move_mesh_flag"].GetBool(),
                                                            newton_parameters,
                                                            processes_list,
                                                            post_process
                                                            )

def  AuxiliaryMPCNewton(computing_model_part, mechanical_scheme, mechanical_convergence_criterion, builder_and_solver, settings, contact_settings):
    newton_parameters = KM.Parameters("""{}""")
    parameter_list = ["inner_loop_iterations", "update_each_nl_iteration", "enforce_ntn"]
    newton_parameters.CopyValuesFromExistingParameters(contact_settings, parameter_list)
    return CSMA.ResidualBasedNewtonRaphsonMPCContactStrategy(computing_model_part,
                                                                mechanical_scheme,
                                                                mechanical_convergence_criterion,
                                                                builder_and_solver,
                                                                settings["max_iteration"].GetInt(),
                                                                settings["compute_reactions"].GetBool(),
                                                                settings["reform_dofs_at_each_step"].GetBool(),
                                                                settings["move_mesh_flag"].GetBool(),
                                                                newton_parameters
                                                                )
