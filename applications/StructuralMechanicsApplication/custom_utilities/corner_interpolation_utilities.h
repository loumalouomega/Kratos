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


// Project includes
#include "includes/element.h"

namespace Kratos
{

/**
 * @brief Linear interpolation of a field between the corner nodes of a geometry of any order, for the elements with several fields
 * @details The corner nodes are the first ones of the geometries of second order. There are only the functions of triangles, quadrilaterals, tetrahedra, prisms and hexahedra
 */
namespace CornerInterpolationUtilities
{

using FunctionsType = array_1d<double, 8>;
using GradientsType = BoundedMatrix<double, 8, 3>;

std::size_t KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GetNumberOfCorners(const Geometry<Node>& rGeometry);

void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateFunctions(const Geometry<Node>& rGeometry, const array_1d<double, 3>& rLocalCoordinates, FunctionsType& rFunctions);

/// Derivatives with the local coordinates
void KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CalculateLocalGradients(const Geometry<Node>& rGeometry, const array_1d<double, 3>& rLocalCoordinates, GradientsType& rGradients);

} // namespace CornerInterpolationUtilities
} // namespace Kratos
