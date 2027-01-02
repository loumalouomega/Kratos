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
KRATOS_CREATE_VARIABLE( double, MAX_GAP_FACTOR )                                  // The factor between the nodal H and the max gap considered to recalculate the penalty

/* For mesh tying mortar condition */
KRATOS_CREATE_VARIABLE( std::string, TYING_VARIABLE )                             // The variable name for the mesh tying
KRATOS_CREATE_VARIABLE( Element::Pointer, PARENT_ELEMENT )                        // The parent element considered in the mesh tying with static condensation

/* Explicit simulation */
KRATOS_CREATE_VARIABLE( double, MAX_GAP_THRESHOLD )                               // The gap considered as threshold to rescale penalty

/* Frictional laws */
KRATOS_CREATE_VARIABLE( FrictionalLaw::Pointer, FRICTIONAL_LAW )                  // The frictional law considered
KRATOS_CREATE_VARIABLE( double, TRESCA_FRICTION_THRESHOLD )                       // The threshold value for Tresca frictional contact
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( FRICTIONAL_CONTRIBUTIONS ) // Area, integral of the gap weighted with the area and number of conditions of a node with a frictional law
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( FRICTIONAL_STATE ) // Pressure, slip velocity and threshold of the last evaluation of the frictional law
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( AREA_WEIGHTED_SLIP ) // Slip of each condition multiplied by its area. Only in the penalty formulation
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( PREVIOUS_TANGENT_TRACTION ) // Tangential traction at the end of the previous step. Only in the penalty formulation
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( FRICTION_COEFFICIENT_DERIVATIVES ) // Derivatives of the effective friction coefficient with respect to the pressure and the slip velocity
KRATOS_CREATE_VARIABLE( double, PRESSURE_SLIP_INTEGRAL ) // Accumulated integral of the contact pressure along the sliding distance
KRATOS_CREATE_VARIABLE( bool, CYCLING_CONTROL ) // If the points that alternate between contact states are treated
KRATOS_CREATE_3D_VARIABLE_WITH_COMPONENTS( ACTIVE_SET_CYCLING ) // Number of stick/slip and open/closed changes of the step and factor of the penalty
KRATOS_CREATE_VARIABLE( double, SLIP_INVERSIONS ) // Times that the traction of a slipping node has been inverted in the step
KRATOS_CREATE_VARIABLE( double, CONTACT_OFFSET ) // Distance from the nodes to the surface of contact along the normal, like half of the thickness of a shell
KRATOS_CREATE_VARIABLE( double, CONTACT_WEAR ) // Depth of the material lost by wear in the surface
KRATOS_CREATE_VARIABLE( double, FRICTION_HEAT_FLUX ) // Heat of the friction by unit of time and area
KRATOS_CREATE_VARIABLE( double, CONTACT_CONDUCTANCE ) // Thermal conductance of the closed contact. With CONTACT_HARDNESS, the one for a pressure equal to it
KRATOS_CREATE_VARIABLE( double, CONTACT_HARDNESS ) // Hardness of the softest surface
KRATOS_CREATE_VARIABLE( double, CONTACT_CONDUCTANCE_EXPONENT ) // Exponent of the pressure in the thermal conductance
KRATOS_CREATE_VARIABLE( double, GAP_CONDUCTIVITY ) // Conductivity of the gas between the surfaces
KRATOS_CREATE_VARIABLE( double, GAP_MINIMUM_THICKNESS ) // Mean thickness of the gas with closed contact, by the roughness
KRATOS_CREATE_VARIABLE( double, CONTACT_RADIATION_COEFFICIENT ) // Constant of Stefan-Boltzmann multiplied by the emissivity of both surfaces
KRATOS_CREATE_VARIABLE( double, CONTACT_TEMPERATURE_OFFSET ) // Value added to the temperatures to get the absolute ones
KRATOS_CREATE_VARIABLE( double, FRICTION_HEAT_FRACTION ) // Part of the heat of the friction that enters in the slave side
KRATOS_CREATE_VARIABLE( double, NITSCHE_SYMMETRY_FACTOR ) // Variant of the contact of Nitsche: 1 symmetric, 0 simplest, -1 stable

// Geometric tolerances
KRATOS_CREATE_VARIABLE( double, INTEGRATION_OVER_TOTAL_AREA_TOLERANCE )           // The factor multiplying the problem length in mortar contact conditions to consider the integration over total area
KRATOS_CREATE_VARIABLE( double, PROBLEM_REFERENCE_LENGTH )                        // The reference size of the computational geometry

}
