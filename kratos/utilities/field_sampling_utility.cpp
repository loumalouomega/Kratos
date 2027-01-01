//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

// Project includes
#include "utilities/field_sampling_utility.h"
#include "utilities/geometry_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "integration/quadrature.h"
#include "integration/line_gauss_legendre_integration_points.h"
#include "integration/triangle_gauss_legendre_integration_points.h"

namespace Kratos
{

namespace
{

/// Points of the rule in the position Order of the list
template<std::size_t TDimension, class... TRules>
Geometry<Node>::IntegrationPointsArrayType GetQuadratureOfList(const std::size_t Order)
{
    Geometry<Node>::IntegrationPointsArrayType result;
    std::size_t i = 0;
    ((++i == Order ? void(result = Quadrature<TRules, TDimension, IntegrationPoint<3>>::GenerateIntegrationPoints()) : void()), ...);
    return result;
}

} // namespace

FieldSamplingUtility::FieldSamplingUtility(
    const ModelPart& rModelPart,
    const std::size_t Order)
    : mrModelPart(rModelPart),
      mOrder(Order)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Order < 1 || Order > 5) << "The order must be between 1 and 5." << std::endl;
    const auto triangle_points = GetQuadratureOfList<2, TriangleGaussLegendreIntegrationPoints1, TriangleGaussLegendreIntegrationPoints2, TriangleGaussLegendreIntegrationPoints3,
        TriangleGaussLegendreIntegrationPoints4, TriangleGaussLegendreIntegrationPoints5>(Order);
    const auto line_points = GetQuadratureOfList<1, LineGaussLegendreIntegrationPoints1, LineGaussLegendreIntegrationPoints2, LineGaussLegendreIntegrationPoints3,
        LineGaussLegendreIntegrationPoints4, LineGaussLegendreIntegrationPoints5>(Order);
    for (const auto& r_point : triangle_points) {
        for (const auto& r_line_point : line_points) {
            mPrismPoints.push_back(IntegrationPoint<3>(r_point.X(), r_point.Y(), 0.5 * (1.0 + r_line_point.X()), 0.5 * r_point.Weight() * r_line_point.Weight()));
        }
    }

    const auto& r_elements = rModelPart.GetCommunicator().LocalMesh().Elements();
    mOffsets.assign(1, 0);
    for (const auto& r_element : r_elements) mOffsets.push_back(mOffsets.back() + GetIntegrationPoints(r_element.GetGeometry()).size());
    mPoints = ZeroMatrix(mOffsets.back(), 3);
    mWeights = ZeroVector(mOffsets.back());

    const auto it_begin = r_elements.begin();
    IndexPartition<std::size_t>(r_elements.size()).for_each(std::make_pair(Matrix(), Vector()), [&](const std::size_t Index, std::pair<Matrix, Vector>& rLocal) {
        auto& r_jacobian = rLocal.first;
        auto& r_N = rLocal.second;
        const auto& r_geometry = (it_begin + Index)->GetGeometry();
        const auto& r_integration_points = GetIntegrationPoints(r_geometry);
        for (std::size_t i = 0; i < r_integration_points.size(); ++i) {
            const std::size_t i_point = mOffsets[Index] + i;
            r_geometry.ShapeFunctionsValues(r_N, r_integration_points[i].Coordinates());
            for (std::size_t j = 0; j < r_geometry.size(); ++j) {
                for (std::size_t k = 0; k < 3; ++k) mPoints(i_point, k) += r_N[j] * r_geometry[j].GetInitialPosition()[k];
            }
            GeometryUtils::JacobianOnInitialConfiguration(r_geometry, r_integration_points[i], r_jacobian);
            mWeights[i_point] = r_integration_points[i].Weight() * MathUtils<double>::GeneralizedDet(r_jacobian);
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const Geometry<Node>::IntegrationPointsArrayType& FieldSamplingUtility::GetIntegrationPoints(const Geometry<Node>& rGeometry) const
{
    if (rGeometry.GetGeometryFamily() == GeometryData::KratosGeometryFamily::Kratos_Prism) return mPrismPoints;
    constexpr GeometryData::IntegrationMethod methods[] = {
        GeometryData::IntegrationMethod::GI_GAUSS_1, GeometryData::IntegrationMethod::GI_GAUSS_2, GeometryData::IntegrationMethod::GI_GAUSS_3,
        GeometryData::IntegrationMethod::GI_GAUSS_4, GeometryData::IntegrationMethod::GI_GAUSS_5};
    for (std::size_t i = mOrder; i > 0; --i) {
        if (rGeometry.HasIntegrationMethod(methods[i - 1]) && rGeometry.IntegrationPointsNumber(methods[i - 1]) > 0) return rGeometry.IntegrationPoints(methods[i - 1]);
    }
    KRATOS_ERROR << "The geometry does not have any quadrature: " << rGeometry << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TDataType>
Matrix FieldSamplingUtility::Calculate(
    const Variable<TDataType>& rVariable,
    const bool Gradients) const
{
    KRATOS_TRY

    constexpr bool is_scalar = std::is_same_v<TDataType, double>;
    constexpr std::size_t components = is_scalar ? 1 : 3;
    const auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    KRATOS_ERROR_IF(r_elements.size() + 1 != mOffsets.size()) << "The elements of the model part have changed." << std::endl;
    Matrix result = ZeroMatrix(mOffsets.back(), Gradients ? 3 * components : components);
    const auto it_begin = r_elements.begin();

    struct LocalStorage
    {
        Matrix Jacobian, Inverse, DN_De, DN_DX;
        Vector N;
    };
    IndexPartition<std::size_t>(r_elements.size()).for_each(LocalStorage(), [&](const std::size_t Index, LocalStorage& rLocal) {
        const auto& r_geometry = (it_begin + Index)->GetGeometry();
        const auto& r_integration_points = GetIntegrationPoints(r_geometry);
        KRATOS_ERROR_IF(Gradients && r_geometry.LocalSpaceDimension() != r_geometry.WorkingSpaceDimension()) << "The gradients need elements with the dimension of the space." << std::endl;
        for (std::size_t i = 0; i < r_integration_points.size(); ++i) {
            const std::size_t i_point = mOffsets[Index] + i;
            if (Gradients) {
                GeometryUtils::JacobianOnInitialConfiguration(r_geometry, r_integration_points[i], rLocal.Jacobian);
                double determinant;
                MathUtils<double>::InvertMatrix(rLocal.Jacobian, rLocal.Inverse, determinant);
                r_geometry.ShapeFunctionsLocalGradients(rLocal.DN_De, r_integration_points[i].Coordinates());
                rLocal.DN_DX = prod(rLocal.DN_De, rLocal.Inverse);
            } else {
                r_geometry.ShapeFunctionsValues(rLocal.N, r_integration_points[i].Coordinates());
            }
            for (std::size_t j = 0; j < r_geometry.size(); ++j) {
                const auto& r_value = r_geometry[j].FastGetSolutionStepValue(rVariable);
                for (std::size_t c = 0; c < components; ++c) {
                    double value;
                    if constexpr (is_scalar) value = r_value;
                    else value = r_value[c];
                    if (Gradients) {
                        for (std::size_t d = 0; d < rLocal.DN_DX.size2(); ++d) result(i_point, 3 * c + d) += rLocal.DN_DX(j, d) * value;
                    } else {
                        result(i_point, c) += rLocal.N[j] * value;
                    }
                }
            }
        }
    });
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix FieldSamplingUtility::CalculateValues(const Variable<double>& rVariable) const { return Calculate(rVariable, false); }

Matrix FieldSamplingUtility::CalculateValues(const Variable<array_1d<double, 3>>& rVariable) const { return Calculate(rVariable, false); }

Matrix FieldSamplingUtility::CalculateGradients(const Variable<double>& rVariable) const { return Calculate(rVariable, true); }

Matrix FieldSamplingUtility::CalculateGradients(const Variable<array_1d<double, 3>>& rVariable) const { return Calculate(rVariable, true); }

} // namespace Kratos
