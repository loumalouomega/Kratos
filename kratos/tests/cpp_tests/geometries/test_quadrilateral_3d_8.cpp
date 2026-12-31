//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <array>
#include <vector>

// External includes

// Project includes
#include "testing/testing.h"
#include "geometries/quadrilateral_3d_8.h"

namespace Kratos::Testing {

/** The local coordinates in a curved facet which is not parallel to any of the coordinate planes, and of a point out of the surface
 */
KRATOS_TEST_CASE_IN_SUITE(Quadrilateral3D8PointLocalCoordinatesCurved, KratosCoreGeometriesFastSuite)
{
    const std::array<std::array<double, 2>, 8> local_coordinates = {{{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}, {0.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}}};
    std::vector<Point::Pointer> points;
    for (const auto& r_local : local_coordinates) {
        const double x = 0.5 * (1.0 + r_local[0]) + 0.1 * r_local[1];
        const double y = 0.4 * (1.0 + r_local[1]);
        points.push_back(Kratos::make_shared<Point>(x, y, 0.5 + 0.3 * x - 0.2 * y + 0.1 * x * x - 0.15 * x * y));
    }
    const Quadrilateral3D8<Point> geometry(PointerVector<Point>{points});

    array_1d<double, 3> point, result;
    for (const double xi : {-1.0, -0.3, 0.0, 0.7}) {
        for (const double eta : {-0.8, 0.0, 0.45, 1.0}) {
            array_1d<double, 3> local = ZeroVector(3);
            local[0] = xi;
            local[1] = eta;
            geometry.GlobalCoordinates(point, local);
            geometry.PointLocalCoordinates(result, point);
            KRATOS_EXPECT_VECTOR_NEAR(result, local, 1.0e-8);
            KRATOS_EXPECT_TRUE(geometry.IsInside(point, result, 1.0e-8));

            // The projection of a point in the direction of the normal
            noalias(point) += 0.01 * geometry.UnitNormal(local);
            geometry.PointLocalCoordinates(result, point);
            KRATOS_EXPECT_VECTOR_NEAR(result, local, 1.0e-6);
            KRATOS_EXPECT_FALSE(geometry.IsInside(point, result, 1.0e-6));
        }
    }
}

} // namespace Kratos::Testing
