// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#if defined(KRATOS_PYTHON)

// System includes

// External includes

// Project includes
#include "includes/define.h"
#include "includes/define_python.h"
#include "contact_structural_mechanics_application_variables.h"
#include "contact_structural_mechanics_application.h"
#include "custom_python/add_custom_strategies_to_python.h"
#include "custom_python/add_custom_processes_to_python.h"
#include "custom_python/add_custom_utilities_to_python.h"
#include "custom_python/add_custom_linear_solvers_to_python.h"
#include "custom_python/add_custom_frictional_laws_to_python.h"

namespace Kratos::Python
{
namespace py = pybind11;

PYBIND11_MODULE(KratosContactStructuralMechanicsApplication, m)
{
    py::class_<KratosContactStructuralMechanicsApplication,
        KratosContactStructuralMechanicsApplication::Pointer,
        KratosApplication >(m, "KratosContactStructuralMechanicsApplication")
        .def(py::init<>())
        ;

    AddCustomStrategiesToPython(m);
    AddCustomUtilitiesToPython(m);
    AddCustomProcessesToPython(m);
    AddCustomLinearSolversToPython(m);
    AddCustomFrictionalLawsToPython(m);

    // Adding enums
    py::enum_<NormalDerivativesComputation>(m, "NormalDerivativesComputation")
    .value("NO_DERIVATIVES_COMPUTATION",NormalDerivativesComputation::NO_DERIVATIVES_COMPUTATION)
    .value("ELEMENTAL_DERIVATIVES",NormalDerivativesComputation::ELEMENTAL_DERIVATIVES)
    .value("NODAL_ELEMENTAL_DERIVATIVES",NormalDerivativesComputation::NODAL_ELEMENTAL_DERIVATIVES)
    .value("NO_DERIVATIVES_COMPUTATION_WITH_NORMAL_UPDATE",NormalDerivativesComputation::NO_DERIVATIVES_COMPUTATION_WITH_NORMAL_UPDATE)
    ;

    //Registering variables in python

    // CONDITIONS
    // CONTACT
    // MPC Contact related variables
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, REACTION_CHECK_STIFFNESS_FACTOR )                       // The reaction factor to be considered on the tension check
    /* Mortar contact */
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONSIDER_TESSELLATION )                                 // If we consider tesellation when doing the mortar segmentation
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, INNER_LOOP_ITERATION )                                  // The number of loops in the simplified semi-smooth inner iteration
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, AUXILIAR_COORDINATES )               // Auxiliary coordinates used to map
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, DELTA_COORDINATES )                  // Delta coordinates used to map
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, INTEGRATION_ORDER_CONTACT )                             // The integration order considered
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, DISTANCE_THRESHOLD )                                    // The distance threshold considered
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ZERO_TOLERANCE_FACTOR )                                 // The epsilon factor considered
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ACTIVE_CHECK_FACTOR )                                   // The factor employed to search an active/inactive node
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_THRESHOLD )                                        // The threshold employed to search an slip/stick node
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, NORMAL_GAP )                                            // The normal gap employed in contact formulation
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, TANGENT_SLIP )                       // The tangent slip employed in contact formulation
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, WEIGHTED_GAP )                                          // The integrated gap employed in mortar formulation
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, WEIGHTED_SLIP )                      // The integrated slip employed in mortar formulation
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, WEIGHTED_SCALAR_RESIDUAL )                              // The integrated scalar residual
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, WEIGHTED_VECTOR_RESIDUAL )           // The integrated vector residual
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ACTIVE_CHECK_FACTOR )                                   // The factor employed to search an active/inactive node
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ACTIVE_SET_COMPUTED )                                   // To know if the active set has been computed
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ACTIVE_SET_CONVERGED )                                  // To know if the active set has converged
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_SET_CONVERGED )                                    // To know if the slip set has converged
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, OPERATOR_THRESHOLD )                                    // Consider objetive/non-objetive formulation threshold
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_AUGMENTATION_COEFFICIENT )                         // Coefficient to improve the slip computation convergence (augmented part related)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, DYNAMIC_FACTOR )                                        // The factor considered for dynamic problems (in order to take intro account the gap evolution)
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, LAGRANGE_MULTIPLIER_CONTACT_PRESSURE )                  // The lagrange multiplier for normal contact pressure
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, AUGMENTED_NORMAL_CONTACT_PRESSURE )                     // The resultant augmented pressure in the normal direction
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, AUGMENTED_TANGENT_CONTACT_PRESSURE ) // The resultant augmented pressure in the tangent direction
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, TANGENT_FACTOR )                                        // The proportion between the tangent and normal penalty
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONSIDER_NORMAL_VARIATION )                             // A value used to check if consider normal variation or not
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ADAPT_PENALTY )                                         // To set if the penalty is recalculated or not
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, MAX_GAP_FACTOR )                                        // The factor between the nodal H and the max gap considered to recalculate the penalty
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, MAX_GAP_THRESHOLD )                                     // The gap considered as threshold to rescale penalty
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, TYING_VARIABLE )                                        // The variable name for the mesh tying
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, TRESCA_FRICTION_THRESHOLD )                             // The threshold value for Tresca frictional contact
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, FRICTIONAL_CONTRIBUTIONS ) // Area, integral of the gap weighted with the area and number of conditions of a node with a frictional law
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, FRICTIONAL_STATE ) // Pressure, slip velocity and threshold of the last evaluation of the frictional law
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, AREA_WEIGHTED_SLIP ) // Slip of each condition multiplied by its area. Only in the penalty formulation
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, PREVIOUS_TANGENT_TRACTION ) // Tangential traction at the end of the previous step. Only in the penalty formulation
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, FRICTION_COEFFICIENT_DERIVATIVES ) // Derivatives of the effective friction coefficient with respect to the pressure and the slip velocity
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, PRESSURE_SLIP_INTEGRAL ) // Accumulated integral of the contact pressure along the sliding distance
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CYCLING_CONTROL ) // If the points that alternate between contact states are treated
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, ACTIVE_SET_CYCLING ) // Number of stick/slip and open/closed changes of the step and factor of the penalty
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_INVERSIONS ) // Times that the traction of a slipping node has been inverted in the step
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_OFFSET ) // Distance from the nodes to the surface of contact along the normal, like half of the thickness of a shell
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_WEAR ) // Depth of the material lost by wear in the surface
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_HEAT_FLUX ) // Heat of the friction by unit of time and area
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_CONDUCTANCE ) // Thermal conductance of the closed contact. With CONTACT_HARDNESS, the one for a pressure equal to it
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_HARDNESS ) // Hardness of the softest surface
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_CONDUCTANCE_EXPONENT ) // Exponent of the pressure in the thermal conductance
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, GAP_CONDUCTIVITY ) // Conductivity of the gas between the surfaces
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, GAP_MINIMUM_THICKNESS ) // Mean thickness of the gas with closed contact, by the roughness
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_RADIATION_COEFFICIENT ) // Constant of Stefan-Boltzmann multiplied by the emissivity of both surfaces
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, CONTACT_TEMPERATURE_OFFSET ) // Value added to the temperatures to get the absolute ones
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_HEAT_FRACTION ) // Part of the heat of the friction that enters in the slave side
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, NITSCHE_SYMMETRY_FACTOR ) // Variant of the contact of Nitsche: 1 symmetric, 0 simplest, -1 stable
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, INTEGRATION_OVER_TOTAL_AREA_TOLERANCE )                 // The factor multiplying the problem length in mortar contact conditions to consider the integration over total area
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, PROBLEM_REFERENCE_LENGTH )                              // The reference size of the computational geometry
}


}  // namespace Python::Kratos.

#endif // KRATOS_PYTHON defined
