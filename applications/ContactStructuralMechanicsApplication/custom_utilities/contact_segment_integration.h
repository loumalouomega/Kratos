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
#pragma once

// System includes

// External includes

// Project includes
#include "utilities/exact_mortar_segmentation_utility.h"
#include "utilities/geometrical_projection_utilities.h"
#include "utilities/mortar_utilities.h"

// Application includes
#include "custom_utilities/contact_offset_utilities.h"

namespace Kratos
{

/**
 * @class ContactSegmentIntegration
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Integration in the common area of two faces of surfaces in contact, with meshes that do not match
 * @details In 3D the common area is the one of the mortar conditions (ExactMortarIntegrationUtility), and in 2D the projection of the master face along the normal of the slave one
 * @tparam TDim The dimension
 * @tparam TNumNodes The number of nodes of the slave face
 * @tparam TNumNodesMaster The number of nodes of the master face
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster = TNumNodes>
class ContactSegmentIntegration
{
public:
    using GeometryType = Geometry<Node>;

    /// Values in an integration point
    struct PointData
    {
        Vector SlaveFunctions;       /// Shape functions of the nodes of the slave face
        Vector MasterFunctions;      /// Shape functions of the nodes of the master face, in the projected point
        array_1d<double, 3> Normal;  /// The one of the slave face
        double Gap = 0.0;            /// Distance between both surfaces, with the offsets
        double Weight = 0.0;         /// Area of the point
        array_1d<double, 3> SlaveLocal = ZeroVector(3);   /// Local coordinates in the slave face
        array_1d<double, 3> MasterLocal = ZeroVector(3);  /// Local coordinates in the master face
    };

    /**
     * @brief Call a function in each integration point of the common area
     * @param rSlave, rMaster The faces
     * @param rFunction Function with a PointData
     */
    template<class TFunction>
    static void ForEachPoint(const GeometryType& rSlave, const GeometryType& rMaster, TFunction&& rFunction)
    {
        using IntegrationUtility = ExactMortarIntegrationUtility<TDim, TNumNodes, false, TNumNodesMaster>;
        using DecompositionType = typename std::conditional<TDim == 2, Line2D2<Point>, Triangle3D3<Point>>::type;

        const array_1d<double, 3> slave_normal = GetNormal(rSlave), master_normal = GetNormal(rMaster);
        typename IntegrationUtility::ConditionArrayListType cells;
        if constexpr (TDim == 2) {
            // The general utility uses the normals of the nodes, which the thermal models may not have
            const array_1d<double, 3> half_side = 0.5 * (rSlave[1].Coordinates() - rSlave[0].Coordinates());
            const array_1d<double, 3> center = 0.5 * (rSlave[1].Coordinates() + rSlave[0].Coordinates());
            const double square = inner_prod(half_side, half_side);
            const array_1d<double, 3> first = rMaster[0].Coordinates() - center, second = rMaster[1].Coordinates() - center;
            const double first_coordinate = inner_prod(first, half_side) / square, second_coordinate = inner_prod(second, half_side) / square;
            const double lower = std::max(-1.0, std::min(first_coordinate, second_coordinate)), upper = std::min(1.0, std::max(first_coordinate, second_coordinate));
            if (upper - lower < 1.0e-12) return;
            cells.resize(1);
            cells[0][0].Coordinates() = ZeroVector(3);
            cells[0][1].Coordinates() = ZeroVector(3);
            cells[0][0].X() = lower;
            cells[0][1].X() = upper;
        } else {
            IntegrationUtility integration_utility(2, 1.0e24);
            // The utility does not change the geometries
            if (!integration_utility.GetExactIntegration(const_cast<GeometryType&>(rSlave), slave_normal, const_cast<GeometryType&>(rMaster), master_normal, cells)) return;
        }

        std::array<double, TNumNodes> slave_offsets;
        std::array<double, TNumNodesMaster> master_offsets;
        for (std::size_t i = 0; i < TNumNodes; ++i) slave_offsets[i] = ContactOffsetUtilities::GetOffset(rSlave[i]);
        for (std::size_t i = 0; i < TNumNodesMaster; ++i) master_offsets[i] = ContactOffsetUtilities::GetOffset(rMaster[i]);

        PointData data;
        noalias(data.Normal) = slave_normal;
        for (const auto& r_cell : cells) {
            PointerVector<Point> points(TDim);
            for (std::size_t i = 0; i < TDim; ++i) {
                Point global;
                rSlave.GlobalCoordinates(global, r_cell[i]);
                points(i) = Kratos::make_shared<Point>(global);
            }
            const DecompositionType cell(points);
            const bool is_degenerated = [&]() {
                if constexpr (TDim == 2) return MortarUtilities::LengthCheck(cell, rSlave.Length() * 1.0e-12);
                else return MortarUtilities::HeronCheck(cell);
            }();
            if (is_degenerated) continue;
            for (const auto& r_point : cell.IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_2)) {
                Point global, projected;
                array_1d<double, 3> slave_local, master_local;
                cell.GlobalCoordinates(global, r_point.Coordinates());
                rSlave.PointLocalCoordinates(slave_local, global);
                rSlave.ShapeFunctionsValues(data.SlaveFunctions, slave_local);
                // Along the normal of the slave face
                const double distance = GeometricalProjectionUtilities::FastProjectDirection(rMaster, global, projected, slave_normal, master_normal);
                rMaster.PointLocalCoordinates(master_local, projected);
                rMaster.ShapeFunctionsValues(data.MasterFunctions, master_local);
                data.Gap = inner_prod(projected.Coordinates() - global.Coordinates(), slave_normal);
                KRATOS_DEBUG_ERROR_IF(std::isnan(distance)) << "The projection to the master face is not possible." << std::endl;
                for (std::size_t i = 0; i < TNumNodes; ++i) data.Gap -= data.SlaveFunctions[i] * slave_offsets[i];
                for (std::size_t i = 0; i < TNumNodesMaster; ++i) data.Gap -= data.MasterFunctions[i] * master_offsets[i];
                noalias(data.SlaveLocal) = slave_local;
                noalias(data.MasterLocal) = master_local;
                data.Weight = r_point.Weight() * cell.DeterminantOfJacobian(r_point);
                rFunction(data);
            }
        }
    }

    static array_1d<double, 3> GetNormal(const GeometryType& rGeometry)
    {
        array_1d<double, 3> local;
        rGeometry.PointLocalCoordinates(local, rGeometry.Center());
        return rGeometry.UnitNormal(local);
    }
};

} // namespace Kratos
