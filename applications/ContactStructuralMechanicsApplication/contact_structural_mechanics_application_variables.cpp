// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix
//

// System includes

// External includes

// Project includes
#include "contact_structural_mechanics_application_variables.h"

namespace Kratos
{
using GeometryType = Geometry<Node>;

// VARIABLES
// MPC Contact related variables
KRATOS_CREATE_VARIABLE( MasterSlaveConstraint::Pointer, CONSTRAINT_POINTER )      // Pointer to the constraint of the condition
KRATOS_CREATE_VARIABLE( double, REACTION_CHECK_STIFFNESS_FACTOR )                 // The reaction factor to be considered on the tension check

/* Mortar method general variables */
KRATOS_CREATE_VARIABLE( bool, CONSIDER_TESSELLATION )                             // If we consider tesellation when doing the mortar segmentation
KRATOS_CREATE_VARIABLE( int , INNER_LOOP_ITERATION )                              // The number of loops in the simplified semi-smooth inner iteration
KRATOS_CREATE_VARIABLE( int , INTEGRATION_ORDER_CONTACT )                         // The integration order computed in the contact
KRATOS_CREATE_VARIABLE( double, DISTANCE_THRESHOLD )                              // The distance threshold considered
KRATOS_CREATE_VARIABLE( double, ZERO_TOLERANCE_FACTOR )                           // The epsilon factor considered
KRATOS_CREATE_VARIABLE( double, ACTIVE_CHECK_FACTOR )                             // The factor employed to search an active/inactive node
KRATOS_CREATE_VARIABLE( double, SLIP_THRESHOLD )                                  // The threshold employed to search an slip/stick node
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( AUXILIAR_COORDINATES )                 // Auxiliary coordinates used to map
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( DELTA_COORDINATES )                    // Delta coordinates used to map
KRATOS_CREATE_VARIABLE( double, NORMAL_GAP )                                      // The normal gap employed in contact formulation
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( TANGENT_SLIP )                         // The tangent slip gap employed in contact formulation

/* Weighted values */
KRATOS_CREATE_VARIABLE( double, WEIGHTED_GAP )                                    // The integrated gap employed in mortar formulation
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( WEIGHTED_SLIP )                        // The integrated slip employed in mortar formulation
KRATOS_CREATE_VARIABLE( double, WEIGHTED_SCALAR_RESIDUAL )                        // The integrated scalar residual
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( WEIGHTED_VECTOR_RESIDUAL )             // The integrated vector residual

/* For ALM mortar condition */
KRATOS_CREATE_VARIABLE( bool, ACTIVE_SET_COMPUTED )                               // To know if the active set has been computed
KRATOS_CREATE_VARIABLE( bool, ACTIVE_SET_CONVERGED )                              // To know if the active set has converged
KRATOS_CREATE_VARIABLE( bool, SLIP_SET_CONVERGED )                                // To know if the slip set has converged
KRATOS_CREATE_VARIABLE( double, OPERATOR_THRESHOLD )                              // Consider objetive/non-objetive formulation threshold
KRATOS_CREATE_VARIABLE( double, SLIP_AUGMENTATION_COEFFICIENT )                   // Coefficient to improve the slip computation convergence (augmented part related)
KRATOS_CREATE_VARIABLE( double, DYNAMIC_FACTOR )                                  // The factor considered for dynamic problems (in order to take intro account the gap evolution)
KRATOS_CREATE_VARIABLE( double, LAGRANGE_MULTIPLIER_CONTACT_PRESSURE )            // The lagrange multiplier for normal contact pressure
KRATOS_CREATE_VARIABLE( double, AUGMENTED_NORMAL_CONTACT_PRESSURE )               // The resultant augmented pressure in the normal direction
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( AUGMENTED_TANGENT_CONTACT_PRESSURE )   // The resultant augmented pressure in the tangent direction
KRATOS_CREATE_VARIABLE( int, CONSIDER_NORMAL_VARIATION )                          // A value used to check if consider normal variation or not
KRATOS_CREATE_VARIABLE( bool, ADAPT_PENALTY )                                     // To set if the penalty is recalculated or not
KRATOS_CREATE_VARIABLE( bool, EXPLICIT_CONTACT )                                  // If the forces are assembled by an explicit scheme, which moves the mesh at the end of the step
KRATOS_CREATE_VARIABLE( double, MAX_GAP_FACTOR )                                  // The factor between the nodal H and the max gap considered to recalculate the penalty

/* For mesh tying mortar condition */
KRATOS_CREATE_VARIABLE( std::string, TYING_VARIABLE )                             // The variable name for the mesh tying
KRATOS_CREATE_VARIABLE( Element::Pointer, PARENT_ELEMENT )                        // The parent element considered in the mesh tying with static condensation

/* Explicit simulation */
KRATOS_CREATE_VARIABLE( double, MAX_GAP_THRESHOLD )                               // The gap considered as threshold to rescale penalty

/* Frictional laws */
KRATOS_CREATE_VARIABLE( FrictionalLaw::Pointer, FRICTIONAL_LAW )                  // The frictional law considered
KRATOS_CREATE_VARIABLE( double, TRESCA_FRICTION_THRESHOLD )                       // The threshold value for Tresca frictional contact
KRATOS_CREATE_VARIABLE( double, FRICTION_COHESION )                               // The threshold without normal pressure
KRATOS_CREATE_VARIABLE( double, FRICTION_POWER_COEFFICIENT )                      // The coefficient of the power law of friction
KRATOS_CREATE_VARIABLE( double, FRICTION_POWER_EXPONENT )                         // The exponent of the power law of friction
KRATOS_CREATE_VARIABLE( double, FRICTION_REFERENCE_PRESSURE )                     // The pressure below which the power law of friction is linear
KRATOS_CREATE_VARIABLE( double, FRICTION_FACTOR )                                 // The friction factor, between zero and one
KRATOS_CREATE_VARIABLE( double, FRICTION_SHEAR_YIELD_STRESS )                     // The shear yield stress of the softest solid in contact
KRATOS_CREATE_VARIABLE( double, STATIC_FRICTION_COEFFICIENT )                     // The friction coefficient without slip
KRATOS_CREATE_VARIABLE( double, DYNAMIC_FRICTION_COEFFICIENT )                    // The friction coefficient with a big slip or slip velocity
KRATOS_CREATE_VARIABLE( double, FRICTION_DECAY_COEFFICIENT )                      // The decay of the friction coefficient with the slip velocity
KRATOS_CREATE_VARIABLE( double, FRICTION_CRITICAL_SLIP )                          // The slip needed to change the friction coefficient
KRATOS_CREATE_VARIABLE( double, STRIBECK_VELOCITY )                               // The velocity of the Stribeck effect
KRATOS_CREATE_VARIABLE( double, VISCOUS_FRICTION_COEFFICIENT )                    // The increment of the friction coefficient by unit of slip velocity
KRATOS_CREATE_VARIABLE( double, RATE_STATE_DIRECT_EFFECT )                        // The coefficient of the direct effect (a) of the rate and state law
KRATOS_CREATE_VARIABLE( double, RATE_STATE_EVOLUTION_EFFECT )                     // The coefficient of the evolution effect (b) of the rate and state law
KRATOS_CREATE_VARIABLE( double, REFERENCE_SLIP_VELOCITY )                         // The slip velocity corresponding to the reference friction coefficient
KRATOS_CREATE_VARIABLE( double, MINIMUM_SLIP_VELOCITY )                           // The slip velocity which regularises the rate and state law
KRATOS_CREATE_VARIABLE( double, WORN_FRICTION_COEFFICIENT )                       // The friction coefficient of the worn surface
KRATOS_CREATE_VARIABLE( double, FRICTION_CRITICAL_WORK )                          // The frictional work by unit of area needed to wear the surface
KRATOS_CREATE_VARIABLE( double, ARCHARD_WEAR_COEFFICIENT )                        // The wear depth by unit of pressure and slip
KRATOS_CREATE_VARIABLE( double, FRICTION_REFERENCE_TEMPERATURE )                  // The temperature below which the friction coefficient is constant
KRATOS_CREATE_VARIABLE( double, FRICTION_LIMIT_TEMPERATURE )                      // The temperature without friction
KRATOS_CREATE_VARIABLE( double, FRICTION_TEMPERATURE_EXPONENT )                   // The exponent of the thermal softening of the friction
KRATOS_CREATE_VARIABLE( double, ACCUMULATED_SLIP )                                // The slip accumulated by the node
KRATOS_CREATE_VARIABLE( double, RATE_STATE_VARIABLE )                             // The state (time) of the rate and state law
KRATOS_CREATE_VARIABLE( double, FRICTIONAL_WORK )                                 // The frictional work by unit of area
KRATOS_CREATE_VARIABLE( double, WEAR_DEPTH )                                      // The wear depth, which does not modify the geometry
KRATOS_CREATE_VARIABLE( double, FRICTION_COEFFICIENT_2 )                          // The friction coefficient perpendicular to FRICTION_DIRECTION
KRATOS_CREATE_VARIABLE( double, SLIP_POTENTIAL_COEFFICIENT_1 )                    // The coefficient of the slip potential in FRICTION_DIRECTION
KRATOS_CREATE_VARIABLE( double, SLIP_POTENTIAL_COEFFICIENT_2 )                    // The coefficient of the slip potential perpendicular to FRICTION_DIRECTION
KRATOS_CREATE_VARIABLE( double, BRISTLE_STIFFNESS )                               // The stiffness of the bristles, by unit of pressure
KRATOS_CREATE_VARIABLE( double, BRISTLE_DAMPING )                                 // The damping of the bristles, by unit of pressure
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( FRICTION_DIRECTION )                   // The material direction of the orthotropic friction
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( BRISTLE_DEFLECTION )                   // The deflection of the bristles
KRATOS_CREATE_VARIABLE( Vector, SLIP_WEIGHTS )                                    // The weights of the slip in the slave nodes of a condition
KRATOS_CREATE_VARIABLE( Matrix, MASTER_SLIP_WEIGHTS )                             // The part of SLIP_WEIGHTS corresponding to each master node (columns) of a condition
KRATOS_CREATE_VARIABLE( double, FRICTIONAL_HEAT_FLUX )                            // The heat generated by the friction, by unit of area and time
KRATOS_CREATE_VARIABLE( int, TRIBOLOGICAL_SURFACE )                               // The index of the surface (material and state) of a contact geometry, zero if it is not identified

// Geometric tolerances
KRATOS_CREATE_VARIABLE( double, INTEGRATION_OVER_TOTAL_AREA_TOLERANCE )           // The factor multiplying the problem length in mortar contact conditions to consider the integration over total area
KRATOS_CREATE_VARIABLE( double, PROBLEM_REFERENCE_LENGTH )                        // The reference size of the computational geometry

}
