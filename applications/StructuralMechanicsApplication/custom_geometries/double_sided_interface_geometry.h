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
#include <memory>

// Project includes
#include "geometries/geometry.h"
#include "includes/node.h"

namespace Kratos
{

/**
 * @class DoubleSidedInterfaceGeometry
 * @ingroup StructuralMechanicsApplication
 * @brief Container of the nodes of a quadratic interface: first the ones of the lower side, and then the ones of the upper side in the same order
 * @details The core has geometries of linear interfaces only. It has no integration points, because the elements calculate the ones that they need in the middle surface.
 * @tparam TSideGeometry The geometry of each side: Line2D3, Triangle3D6 or Quadrilateral3D8
 * @tparam TNumNodes The nodes of each side
 */
template<class TSideGeometry, std::size_t TNumNodes>
class DoubleSidedInterfaceGeometry
    : public Geometry<Node>
{
public:
    using BaseType = Geometry<Node>;
    using BaseType::Create;

    KRATOS_CLASS_POINTER_DEFINITION(DoubleSidedInterfaceGeometry);

    explicit DoubleSidedInterfaceGeometry(const PointsArrayType& rPoints)
        : BaseType(rPoints, &GetData())
    {
        KRATOS_ERROR_IF(rPoints.size() != 2 * TNumNodes) << "The interface has " << rPoints.size() << " nodes instead of " << 2 * TNumNodes << "." << std::endl;
    }

    DoubleSidedInterfaceGeometry(const IndexType GeometryId, const PointsArrayType& rPoints)
        : BaseType(GeometryId, rPoints, &GetData())
    {
    }

    BaseType::Pointer Create(const PointsArrayType& rPoints) const override
    {
        return Kratos::make_shared<DoubleSidedInterfaceGeometry>(rPoints);
    }

    BaseType::Pointer Create(const IndexType NewGeometryId, const PointsArrayType& rPoints) const override
    {
        return Kratos::make_shared<DoubleSidedInterfaceGeometry>(NewGeometryId, rPoints);
    }

    /// Length or area of the middle surface
    double DomainSize() const override { return GetMiddle().DomainSize(); }
    double Length() const override { return GetMiddle().Length(); }
    double Area() const override { return GetMiddle().Area(); }

    /// Both sides
    GeometriesArrayType GenerateBoundariesEntities() const override
    {
        GeometriesArrayType sides;
        for (std::size_t side = 0; side < 2; ++side) {
            PointsArrayType points;
            for (std::size_t i = 0; i < TNumNodes; ++i) points.push_back(this->pGetPoint(side * TNumNodes + i));
            sides.push_back(Kratos::make_shared<TSideGeometry>(points));
        }
        return sides;
    }

    std::string Info() const override { return "Interface geometry with two quadratic sides"; }

    void PrintInfo(std::ostream& rOStream) const override { rOStream << Info(); }

    void PrintData(std::ostream& rOStream) const override
    {
        for (const auto& r_node : *this) rOStream << r_node.Id() << " ";
    }

private:
    DoubleSidedInterfaceGeometry() : BaseType(PointsArrayType(), &GetData()) {}

    static const GeometryData& GetData()
    {
        static constexpr std::size_t local_dimension = TNumNodes == 3 ? 1 : 2;
        static const GeometryDimension dimension(local_dimension + 1, local_dimension);
        static const GeometryData data(&dimension, GeometryData::IntegrationMethod::GI_GAUSS_1, {}, {}, {});
        return data;
    }

    TSideGeometry GetMiddle() const
    {
        PointsArrayType points;
        for (std::size_t i = 0; i < TNumNodes; ++i) {
            const array_1d<double, 3> position = 0.5 * ((*this)[i].Coordinates() + (*this)[TNumNodes + i].Coordinates());
            points.push_back(Kratos::make_intrusive<Node>(i + 1, position[0], position[1], position[2]));
        }
        return TSideGeometry(points);
    }

    friend class Serializer;

    void save(Serializer& rSerializer) const override { KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType); }

    void load(Serializer& rSerializer) override { KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType); }
};

} // namespace Kratos
