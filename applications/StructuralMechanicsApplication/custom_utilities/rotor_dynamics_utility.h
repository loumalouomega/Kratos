//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <string>
#include <vector>

// Project includes
#include "includes/define.h"
#include "includes/ublas_interface.h"

namespace Kratos
{

/**
 * @namespace RotorDynamicsUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Matrices of shafts that are not the sum of the ones of the elements
 */
namespace RotorDynamicsUtility
{
    /**
     * @brief Matrix - C R of the damping of the parts that turn: their forces are C (v - w R u), where R u = axis x u (also for the rotations), so for each unit of angular velocity the stiffness has this matrix. It is not symmetric
     * @param rDamping C, with one row for each degree of freedom
     * @param rDofNodeIds Nodes of the degrees of freedom, sorted or not
     * @param rDofNames Names of the degrees of freedom. Only DISPLACEMENT and ROTATION turn
     * @param rAxis Direction of the axis
     */
    CompressedMatrix KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateCirculatoryMatrix(
        const CompressedMatrix& rDamping,
        const std::vector<std::size_t>& rDofNodeIds,
        const std::vector<std::string>& rDofNames,
        const array_1d<double, 3>& rAxis);

} // namespace RotorDynamicsUtility

} // namespace Kratos
