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
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, EXPLICIT_CONTACT )                                      // If the forces are assembled by an explicit scheme, which moves the mesh at the end of the step
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, MAX_GAP_FACTOR )                                        // The factor between the nodal H and the max gap considered to recalculate the penalty
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, MAX_GAP_THRESHOLD )                                     // The gap considered as threshold to rescale penalty
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, TYING_VARIABLE )                                        // The variable name for the mesh tying
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTIONAL_LAW )                                        // The frictional law considered
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, TRESCA_FRICTION_THRESHOLD )                             // The threshold value for Tresca frictional contact
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_COHESION )                                     // The threshold without normal pressure
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_POWER_COEFFICIENT )                            // The coefficient of the power law of friction
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_POWER_EXPONENT )                               // The exponent of the power law of friction
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_REFERENCE_PRESSURE )                           // The pressure below which the power law of friction is linear
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_FACTOR )                                       // The friction factor, between zero and one
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_SHEAR_YIELD_STRESS )                           // The shear yield stress of the softest solid in contact
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, STATIC_FRICTION_COEFFICIENT )                           // The friction coefficient without slip
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, DYNAMIC_FRICTION_COEFFICIENT )                          // The friction coefficient with a big slip or slip velocity
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_DECAY_COEFFICIENT )                            // The decay of the friction coefficient with the slip velocity
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_CRITICAL_SLIP )                                // The slip needed to change the friction coefficient
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, STRIBECK_VELOCITY )                                     // The velocity of the Stribeck effect
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, VISCOUS_FRICTION_COEFFICIENT )                          // The increment of the friction coefficient by unit of slip velocity
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, RATE_STATE_DIRECT_EFFECT )                              // The coefficient of the direct effect (a) of the rate and state law
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, RATE_STATE_EVOLUTION_EFFECT )                           // The coefficient of the evolution effect (b) of the rate and state law
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, REFERENCE_SLIP_VELOCITY )                               // The slip velocity corresponding to the reference friction coefficient
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, MINIMUM_SLIP_VELOCITY )                                 // The slip velocity which regularises the rate and state law
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, WORN_FRICTION_COEFFICIENT )                             // The friction coefficient of the worn surface
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_CRITICAL_WORK )                                // The frictional work by unit of area needed to wear the surface
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ARCHARD_WEAR_COEFFICIENT )                              // The wear depth by unit of pressure and slip
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_REFERENCE_TEMPERATURE )                        // The temperature below which the friction coefficient is constant
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_LIMIT_TEMPERATURE )                            // The temperature without friction
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_TEMPERATURE_EXPONENT )                         // The exponent of the thermal softening of the friction
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, ACCUMULATED_SLIP )                                      // The slip accumulated by the node
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, RATE_STATE_VARIABLE )                                   // The state (time) of the rate and state law
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTIONAL_WORK )                                       // The frictional work by unit of area
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, WEAR_DEPTH )                                            // The wear depth, which does not modify the geometry
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTION_COEFFICIENT_2 )                                // The friction coefficient perpendicular to FRICTION_DIRECTION
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_POTENTIAL_COEFFICIENT_1 )                          // The coefficient of the slip potential in FRICTION_DIRECTION
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_POTENTIAL_COEFFICIENT_2 )                          // The coefficient of the slip potential perpendicular to FRICTION_DIRECTION
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, BRISTLE_STIFFNESS )                                     // The stiffness of the bristles, by unit of pressure
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, BRISTLE_DAMPING )                                       // The damping of the bristles, by unit of pressure
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, FRICTION_DIRECTION )                 // The material direction of the orthotropic friction
    KRATOS_REGISTER_IN_PYTHON_3D_VARIABLE_WITH_COMPONENTS(m, BRISTLE_DEFLECTION )                 // The deflection of the bristles
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, SLIP_WEIGHTS )                                          // The weights of the slip in the slave nodes of a condition
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, MASTER_SLIP_WEIGHTS )                                   // The part of SLIP_WEIGHTS corresponding to each master node (columns) of a condition
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, FRICTIONAL_HEAT_FLUX )                                  // The heat generated by the friction, by unit of area and time
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, TRIBOLOGICAL_SURFACE )                                  // The index of the surface (material and state) of a contact geometry, zero if it is not identified
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, INTEGRATION_OVER_TOTAL_AREA_TOLERANCE )                 // The factor multiplying the problem length in mortar contact conditions to consider the integration over total area
    KRATOS_REGISTER_IN_PYTHON_VARIABLE(m, PROBLEM_REFERENCE_LENGTH )                              // The reference size of the computational geometry
}


}  // namespace Python::Kratos.

#endif // KRATOS_PYTHON defined
