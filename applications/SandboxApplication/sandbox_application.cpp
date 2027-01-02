//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

// System includes

// External includes

// Project includes
#include "geometries/hexahedra_3d_20.h"
#include "geometries/hexahedra_3d_27.h"
#include "geometries/hexahedra_3d_8.h"
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/line_2d_4.h"
#include "geometries/line_2d_5.h"
#include "geometries/line_3d_2.h"
#include "geometries/line_3d_3.h"
#include "geometries/point_2d.h"
#include "geometries/point_3d.h"
#include "geometries/prism_3d_15.h"
#include "geometries/prism_3d_6.h"
#include "geometries/pyramid_3d_13.h"
#include "geometries/pyramid_3d_5.h"
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/tetrahedra_3d_10.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/triangle_2d_10.h"
#include "geometries/triangle_2d_15.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"

// Application includes
#include "sandbox_application.h"
#include "sandbox_application_variables.h"

namespace Kratos {

KratosSandboxApplication::KratosSandboxApplication()
    : KratosApplication("SandboxApplication"),
      mSandboxElement2D3N(0, Kratos::make_shared<Triangle2D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxElement2D6N(0, Kratos::make_shared<Triangle2D6<NodeType>>(GeometryType::PointsArrayType(6))),
      mSandboxElement2D10N(0, Kratos::make_shared<Triangle2D10<NodeType>>(GeometryType::PointsArrayType(10))),
      mSandboxElement2D15N(0, Kratos::make_shared<Triangle2D15<NodeType>>(GeometryType::PointsArrayType(15))),
      mSandboxElement3D4N(0, Kratos::make_shared<Tetrahedra3D4<NodeType>>(GeometryType::PointsArrayType(4))),
      mSandboxElement3D10N(0, Kratos::make_shared<Tetrahedra3D10<NodeType>>(GeometryType::PointsArrayType(10))),
      mSandboxElement2D4N(0, Kratos::make_shared<Quadrilateral2D4<NodeType>>(GeometryType::PointsArrayType(4))),
      mSandboxElement2D8N(0, Kratos::make_shared<Quadrilateral2D8<NodeType>>(GeometryType::PointsArrayType(8))),
      mSandboxElement2D9N(0, Kratos::make_shared<Quadrilateral2D9<NodeType>>(GeometryType::PointsArrayType(9))),
      mSandboxElement3D8N(0, Kratos::make_shared<Hexahedra3D8<NodeType>>(GeometryType::PointsArrayType(8))),
      mSandboxElement3D20N(0, Kratos::make_shared<Hexahedra3D20<NodeType>>(GeometryType::PointsArrayType(20))),
      mSandboxElement3D27N(0, Kratos::make_shared<Hexahedra3D27<NodeType>>(GeometryType::PointsArrayType(27))),
      mSandboxElementLine2D2N(0, Kratos::make_shared<Line2D2<NodeType>>(GeometryType::PointsArrayType(2))),
      mSandboxElementLine2D3N(0, Kratos::make_shared<Line2D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxElementLine2D4N(0, Kratos::make_shared<Line2D4<NodeType>>(GeometryType::PointsArrayType(4))),
      mSandboxElementLine2D5N(0, Kratos::make_shared<Line2D5<NodeType>>(GeometryType::PointsArrayType(5))),
      mSandboxElementLine3D2N(0, Kratos::make_shared<Line3D2<NodeType>>(GeometryType::PointsArrayType(2))),
      mSandboxElementLine3D3N(0, Kratos::make_shared<Line3D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxElementPrism3D6N(0, Kratos::make_shared<Prism3D6<NodeType>>(GeometryType::PointsArrayType(6))),
      mSandboxElementPrism3D15N(0, Kratos::make_shared<Prism3D15<NodeType>>(GeometryType::PointsArrayType(15))),
      mSandboxElementPyramid3D5N(0, Kratos::make_shared<Pyramid3D5<NodeType>>(GeometryType::PointsArrayType(5))),
      mSandboxElementPyramid3D13N(0, Kratos::make_shared<Pyramid3D13<NodeType>>(GeometryType::PointsArrayType(13))),
      mSandboxElementTriangle3D3N(0, Kratos::make_shared<Triangle3D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxElementTriangle3D6N(0, Kratos::make_shared<Triangle3D6<NodeType>>(GeometryType::PointsArrayType(6))),
      mSandboxElementQuad3D4N(0, Kratos::make_shared<Quadrilateral3D4<NodeType>>(GeometryType::PointsArrayType(4))),
      mSandboxElementQuad3D8N(0, Kratos::make_shared<Quadrilateral3D8<NodeType>>(GeometryType::PointsArrayType(8))),
      mSandboxElementQuad3D9N(0, Kratos::make_shared<Quadrilateral3D9<NodeType>>(GeometryType::PointsArrayType(9))),
      mSandboxConditionPoint2D1N(0, Kratos::make_shared<Point2D<NodeType>>(GeometryType::PointsArrayType(1))),
      mSandboxConditionPoint3D1N(0, Kratos::make_shared<Point3D<NodeType>>(GeometryType::PointsArrayType(1))),
      mSandboxCondition2D2N(0, Kratos::make_shared<Line2D2<NodeType>>(GeometryType::PointsArrayType(2))),
      mSandboxCondition2D3N(0, Kratos::make_shared<Line2D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxCondition2D4N(0, Kratos::make_shared<Line2D4<NodeType>>(GeometryType::PointsArrayType(4))),
      mSandboxCondition2D5N(0, Kratos::make_shared<Line2D5<NodeType>>(GeometryType::PointsArrayType(5))),
      mSandboxConditionLine3D2N(0, Kratos::make_shared<Line3D2<NodeType>>(GeometryType::PointsArrayType(2))),
      mSandboxConditionLine3D3N(0, Kratos::make_shared<Line3D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxCondition3D3N(0, Kratos::make_shared<Triangle3D3<NodeType>>(GeometryType::PointsArrayType(3))),
      mSandboxCondition3D6N(0, Kratos::make_shared<Triangle3D6<NodeType>>(GeometryType::PointsArrayType(6))),
      mSandboxCondition3D4N(0, Kratos::make_shared<Quadrilateral3D4<NodeType>>(GeometryType::PointsArrayType(4))),
      mSandboxCondition3D8N(0, Kratos::make_shared<Quadrilateral3D8<NodeType>>(GeometryType::PointsArrayType(8))),
      mSandboxCondition3D9N(0, Kratos::make_shared<Quadrilateral3D9<NodeType>>(GeometryType::PointsArrayType(9)))
{
}

void KratosSandboxApplication::Register()
{
    KRATOS_INFO("") << "Initializing KratosSandboxApplication..." << std::endl;

    // Variables
    KRATOS_REGISTER_VARIABLE(SANDBOX_KERNEL_ID)
    KRATOS_REGISTER_VARIABLE(SANDBOX_KERNEL_KEY)

    // Elements (27 geometries)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D3N", mSandboxElement2D3N)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D6N", mSandboxElement2D6N)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D10N", mSandboxElement2D10N)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D15N", mSandboxElement2D15N)
    KRATOS_REGISTER_ELEMENT("SandboxElement3D4N", mSandboxElement3D4N)
    KRATOS_REGISTER_ELEMENT("SandboxElement3D10N", mSandboxElement3D10N)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D4N", mSandboxElement2D4N)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D8N", mSandboxElement2D8N)
    KRATOS_REGISTER_ELEMENT("SandboxElement2D9N", mSandboxElement2D9N)
    KRATOS_REGISTER_ELEMENT("SandboxElement3D8N", mSandboxElement3D8N)
    KRATOS_REGISTER_ELEMENT("SandboxElement3D20N", mSandboxElement3D20N)
    KRATOS_REGISTER_ELEMENT("SandboxElement3D27N", mSandboxElement3D27N)
    KRATOS_REGISTER_ELEMENT("SandboxElementLine2D2N", mSandboxElementLine2D2N)
    KRATOS_REGISTER_ELEMENT("SandboxElementLine2D3N", mSandboxElementLine2D3N)
    KRATOS_REGISTER_ELEMENT("SandboxElementLine2D4N", mSandboxElementLine2D4N)
    KRATOS_REGISTER_ELEMENT("SandboxElementLine2D5N", mSandboxElementLine2D5N)
    KRATOS_REGISTER_ELEMENT("SandboxElementLine3D2N", mSandboxElementLine3D2N)
    KRATOS_REGISTER_ELEMENT("SandboxElementLine3D3N", mSandboxElementLine3D3N)
    KRATOS_REGISTER_ELEMENT("SandboxElementPrism3D6N", mSandboxElementPrism3D6N)
    KRATOS_REGISTER_ELEMENT("SandboxElementPrism3D15N", mSandboxElementPrism3D15N)
    KRATOS_REGISTER_ELEMENT("SandboxElementPyramid3D5N", mSandboxElementPyramid3D5N)
    KRATOS_REGISTER_ELEMENT("SandboxElementPyramid3D13N", mSandboxElementPyramid3D13N)
    KRATOS_REGISTER_ELEMENT("SandboxElementTriangle3D3N", mSandboxElementTriangle3D3N)
    KRATOS_REGISTER_ELEMENT("SandboxElementTriangle3D6N", mSandboxElementTriangle3D6N)
    KRATOS_REGISTER_ELEMENT("SandboxElementQuad3D4N", mSandboxElementQuad3D4N)
    KRATOS_REGISTER_ELEMENT("SandboxElementQuad3D8N", mSandboxElementQuad3D8N)
    KRATOS_REGISTER_ELEMENT("SandboxElementQuad3D9N", mSandboxElementQuad3D9N)

    // Conditions (13 geometries)
    KRATOS_REGISTER_CONDITION("SandboxConditionPoint2D1N", mSandboxConditionPoint2D1N)
    KRATOS_REGISTER_CONDITION("SandboxConditionPoint3D1N", mSandboxConditionPoint3D1N)
    KRATOS_REGISTER_CONDITION("SandboxCondition2D2N", mSandboxCondition2D2N)
    KRATOS_REGISTER_CONDITION("SandboxCondition2D3N", mSandboxCondition2D3N)
    KRATOS_REGISTER_CONDITION("SandboxCondition2D4N", mSandboxCondition2D4N)
    KRATOS_REGISTER_CONDITION("SandboxCondition2D5N", mSandboxCondition2D5N)
    KRATOS_REGISTER_CONDITION("SandboxConditionLine3D2N", mSandboxConditionLine3D2N)
    KRATOS_REGISTER_CONDITION("SandboxConditionLine3D3N", mSandboxConditionLine3D3N)
    KRATOS_REGISTER_CONDITION("SandboxCondition3D3N", mSandboxCondition3D3N)
    KRATOS_REGISTER_CONDITION("SandboxCondition3D6N", mSandboxCondition3D6N)
    KRATOS_REGISTER_CONDITION("SandboxCondition3D4N", mSandboxCondition3D4N)
    KRATOS_REGISTER_CONDITION("SandboxCondition3D8N", mSandboxCondition3D8N)
    KRATOS_REGISTER_CONDITION("SandboxCondition3D9N", mSandboxCondition3D9N)
}

}  // namespace Kratos.
