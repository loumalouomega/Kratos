//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class FieldSamplingUtility
 * @ingroup KratosCore
 * @brief Values of the interpolation of a nodal field in the points of a high order quadrature
 * @details It gives what is needed to compare a solution with an exact one, in any norm, without another program: the points, their weights, the values and the gradients. All of them
 * are in the configuration without deformation. The quadrature does not depend on the one of the elements.
 */
class KRATOS_API(KRATOS_CORE) FieldSamplingUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(FieldSamplingUtility);

    /// The quadrature is GI_GAUSS_[Order], or the largest one of the geometry if it does not have so many. In the prisms it is the product of the ones of the triangle and the line, because the
    /// rules of the geometry always have the same points in the triangle
    explicit FieldSamplingUtility(
        const ModelPart& rModelPart,
        const std::size_t Order = 5);

    /// Coordinates, one row for each point
    const Matrix& GetPoints() const { return mPoints; }

    /// Area, volume or length of each point
    const Vector& GetWeights() const { return mWeights; }

    /// Values in the current step, with one column for each component
    Matrix CalculateValues(const Variable<double>& rVariable) const;
    Matrix CalculateValues(const Variable<array_1d<double, 3>>& rVariable) const;

    /// Gradients in the current step. The column of the component i and the direction j is 3 i + j
    Matrix CalculateGradients(const Variable<double>& rVariable) const;
    Matrix CalculateGradients(const Variable<array_1d<double, 3>>& rVariable) const;

private:
    using IntegrationPointsArrayType = Geometry<Node>::IntegrationPointsArrayType;

    const ModelPart& mrModelPart;
    std::vector<std::size_t> mOffsets;      /// First point of each element
    Matrix mPoints;
    Vector mWeights;
    std::size_t mOrder;
    IntegrationPointsArrayType mPrismPoints;

    const IntegrationPointsArrayType& GetIntegrationPoints(const Geometry<Node>& rGeometry) const;

    template<class TDataType>
    Matrix Calculate(
        const Variable<TDataType>& rVariable,
        const bool Gradients) const;
};

} // namespace Kratos
