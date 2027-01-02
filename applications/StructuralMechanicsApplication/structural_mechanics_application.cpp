// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Riccardo Rossi
//    Co-authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes
#include "includes/define.h"

#include "structural_mechanics_application_variables.h"
#include "structural_mechanics_application.h"
#include "includes/variables.h"
#include "includes/constitutive_law.h"

#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "geometries/pyramid_3d_5.h"
#include "geometries/pyramid_3d_13.h"
#include "geometries/prism_3d_6.h"
#include "geometries/prism_3d_15.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/tetrahedra_3d_10.h"
#include "geometries/hexahedra_3d_8.h"
#include "geometries/hexahedra_3d_20.h"
#include "geometries/hexahedra_3d_27.h"

#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/line_2d_4.h"
#include "geometries/line_2d_5.h"
#include "geometries/line_3d_2.h"
#include "geometries/line_3d_3.h"
#include "geometries/point_2d.h"
#include "geometries/point_3d.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/triangle_2d_10.h"
#include "geometries/triangle_2d_15.h"
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"

namespace Kratos {

    // We define the node type
    typedef Node NodeType;

KratosStructuralMechanicsApplication::KratosStructuralMechanicsApplication()
    : KratosApplication("StructuralMechanicsApplication"),
      /* ELEMENTS */
      // Adding the truss elements
      mTrussElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mTrussLinearElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mCableElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mLinearTrussElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mUnbondedTendonElement2D3N(0, Element::GeometryType::Pointer(new Line2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mUnbondedTendonElement3D3N(0, Element::GeometryType::Pointer(new Line3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mEmbeddedBeamInterfaceElement2D1N(0, Element::GeometryType::Pointer(new Point2D<NodeType >(Element::GeometryType::PointsArrayType(1)))),
      mEmbeddedBeamInterfaceElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mEmbeddedBeamInterfaceElement3D1N(0, Element::GeometryType::Pointer(new Point3D<NodeType >(Element::GeometryType::PointsArrayType(1)))),
      mEmbeddedBeamInterfaceElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mDiscreteElement3D1N(0, Element::GeometryType::Pointer(new Point3D<NodeType >(Element::GeometryType::PointsArrayType(1)))),
      mDiscreteElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mLargeRotationDiscreteElement3D1N(0, Element::GeometryType::Pointer(new Point3D<NodeType >(Element::GeometryType::PointsArrayType(1)))),
      mSuperelement(0, Element::GeometryType::Pointer(new Point3D<NodeType >(Element::GeometryType::PointsArrayType(1)))),
      mLargeRotationDiscreteElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mLinearTrussElement2D3N(0, Element::GeometryType::Pointer(new Line2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mLinearTrussElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mLinearTrussElement3D3N(0, Element::GeometryType::Pointer(new Line3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mTotalLagrangianTrussElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mTotalLagrangianTrussElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      // Adding the beam elements
      mCrBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mCrLinearBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mCrBeamElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mCrLinearBeamElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mLinearTimoshenkoBeamElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mNonLinearTimoshenkoBeamElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mLinearTimoshenkoBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mNonLinearTimoshenkoBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mForceBasedBeamElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mForceBasedBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mWarpingBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
    mLargeRotationWarpingBeamElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mLinearTimoshenkoBeamElement2D3N(0, Element::GeometryType::Pointer(new Line2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mLinearTimoshenkoCurvedBeamElement2D3N(0, Element::GeometryType::Pointer(new Line2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mLinearTimoshenkoCurvedBeamElement3D3N(0, Element::GeometryType::Pointer(new Line3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      // Adding the shells elements
      mIsotropicShellElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mMITCThickShellElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mMITCThickShellCorotationalElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      // deprecated names
      mShellThickElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mShellThickCorotationalElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      // Deprecated elements, remove by Dec 2026.
      mLegacyThickShellElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mLegacyThickShellCorotationalElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),

      mShellThinCorotationalElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mShellThinElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mShellThinCorotationalElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mShellThickCorotationalElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mCSDSG3ThickShellLinearElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mCSDSG3ThickShellCorotationalElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),

      // Adding the membrane elements
      mMembraneElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mMembraneElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mMembraneElement2D2N(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      // Adding the SPRISM element
      mSolidShellElementSprism3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      // Adding the nodal concentrated element
      mNodalConcentratedElement2D1N(0, Element::GeometryType::Pointer(new Point2D<NodeType >(Element::GeometryType::PointsArrayType(1))), true),
      mNodalConcentratedDampedElement2D1N(0, Element::GeometryType::Pointer(new Point2D<NodeType >(Element::GeometryType::PointsArrayType(1))), false),
      mNodalConcentratedElement3D1N(0, Element::GeometryType::Pointer(new Point3D<NodeType >(Element::GeometryType::PointsArrayType(1))), true),
      mNodalConcentratedDampedElement3D1N(0, Element::GeometryType::Pointer(new Point3D<NodeType >(Element::GeometryType::PointsArrayType(1))), false),
     // Adding the mass elements
      mLineMassElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mSurfaceMassElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSurfaceMassElement3D4N(0, Element::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      // Adding the kinematic linear elements
      mSmallDisplacement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mSmallDisplacement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mSmallDisplacement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),
      mSmallDisplacement2D10N(0, Element::GeometryType::Pointer(new Triangle2D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mSmallDisplacement2D15N(0, Element::GeometryType::Pointer(new Triangle2D15<NodeType >(Element::GeometryType::PointsArrayType(15)))),
      mSmallDisplacement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacement3D5N(0, Element::GeometryType::Pointer(new Pyramid3D5<NodeType >(Element::GeometryType::PointsArrayType(5)))),
      mSmallDisplacement3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mSmallDisplacement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mSmallDisplacement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mSmallDisplacement3D13N(0, Element::GeometryType::Pointer(new Pyramid3D13<NodeType >(Element::GeometryType::PointsArrayType(13)))),
      mSmallDisplacement3D15N(0, Element::GeometryType::Pointer(new Prism3D15<NodeType >(Element::GeometryType::PointsArrayType(15)))),
      mSmallDisplacement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType >(Element::GeometryType::PointsArrayType(20)))),
      mSmallDisplacement3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType >(Element::GeometryType::PointsArrayType(27)))),

      mSmallDisplacementBbar2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementBbar3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mMicroDilationElement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mMicroDilationElement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mMicroDilationElement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType>(Element::GeometryType::PointsArrayType(9)))),
      mMicroDilationElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType>(Element::GeometryType::PointsArrayType(10)))),
      mMicroDilationElement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType>(Element::GeometryType::PointsArrayType(20)))),
      mMicroDilationElement3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType>(Element::GeometryType::PointsArrayType(27)))),
      mSmallDisplacementMixedUPThetaElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType>(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementMixedUPThetaElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedUPThetaElement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mSmallDisplacementMixedUPThetaElement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mSmallDisplacementMixedUPThetaElement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType>(Element::GeometryType::PointsArrayType(9)))),
      mSmallDisplacementMixedUPThetaElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedUPThetaElement3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mSmallDisplacementMixedUPThetaElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mSmallDisplacementMixedUPThetaElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType>(Element::GeometryType::PointsArrayType(10)))),
      mSmallDisplacementMixedUPThetaElement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType>(Element::GeometryType::PointsArrayType(20)))),
      mSmallDisplacementMixedUPThetaElement3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType>(Element::GeometryType::PointsArrayType(27)))),
      mTotalLagrangianMixedUPThetaElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType>(Element::GeometryType::PointsArrayType(3)))),
      mTotalLagrangianMixedUPThetaElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangianMixedUPThetaElement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mTotalLagrangianMixedUPThetaElement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mTotalLagrangianMixedUPThetaElement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType>(Element::GeometryType::PointsArrayType(9)))),
      mTotalLagrangianMixedUPThetaElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangianMixedUPThetaElement3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mTotalLagrangianMixedUPThetaElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mTotalLagrangianMixedUPThetaElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType>(Element::GeometryType::PointsArrayType(10)))),
      mTotalLagrangianMixedUPThetaElement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType>(Element::GeometryType::PointsArrayType(20)))),
      mTotalLagrangianMixedUPThetaElement3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType>(Element::GeometryType::PointsArrayType(27)))),
      mPhaseFieldDamageElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType>(Element::GeometryType::PointsArrayType(3)))),
      mPhaseFieldDamageElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mPhaseFieldDamageElement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mPhaseFieldDamageElement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mPhaseFieldDamageElement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType>(Element::GeometryType::PointsArrayType(9)))),
      mPhaseFieldDamageElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mPhaseFieldDamageElement3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mPhaseFieldDamageElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mPhaseFieldDamageElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType>(Element::GeometryType::PointsArrayType(10)))),
      mPhaseFieldDamageElement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType>(Element::GeometryType::PointsArrayType(20)))),
      mPhaseFieldDamageElement3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType>(Element::GeometryType::PointsArrayType(27)))),
      mPerfectlyMatchedLayerElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType>(Element::GeometryType::PointsArrayType(3)))),
      mPerfectlyMatchedLayerElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mPerfectlyMatchedLayerElement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mPerfectlyMatchedLayerElement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mPerfectlyMatchedLayerElement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType>(Element::GeometryType::PointsArrayType(9)))),
      mPerfectlyMatchedLayerElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),
      mPerfectlyMatchedLayerElement3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType>(Element::GeometryType::PointsArrayType(6)))),
      mPerfectlyMatchedLayerElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType>(Element::GeometryType::PointsArrayType(8)))),
      mPerfectlyMatchedLayerElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType>(Element::GeometryType::PointsArrayType(10)))),
      mPerfectlyMatchedLayerElement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType>(Element::GeometryType::PointsArrayType(20)))),
      mPerfectlyMatchedLayerElement3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType>(Element::GeometryType::PointsArrayType(27)))),

      mSmallDisplacementShiftedBoundaryElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementShiftedBoundaryElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType>(Element::GeometryType::PointsArrayType(4)))),

      mSmallDisplacementMixedVolumetricStrainElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementMixedVolumetricStrainElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedVolumetricStrainElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedVolumetricStrainElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),

      mSmallDisplacementMixedVolumetricStrainOssElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementMixedVolumetricStrainOssElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedVolumetricStrainOssElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedVolumetricStrainOssElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),

      mSmallDisplacementMixedVolumetricStrainOssNonLinearElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementMixedVolumetricStrainOssNonLinearElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedVolumetricStrainOssNonLinearElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedVolumetricStrainOssNonLinearElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),

      mSmallDisplacementMixedStrainElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementMixedStrainElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedStrainElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementMixedStrainElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),


      mTotalLagrangianMixedVolumetricStrainElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mTotalLagrangianMixedVolumetricStrainElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),

      mTotalLagrangianQ1P0MixedElement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mTotalLagrangianQ1P0MixedElement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangianQ1P0MixedElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangianQ1P0MixedElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mTotalLagrangianQ1P0MixedElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mTotalLagrangianQ1P0MixedElement3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType >(Element::GeometryType::PointsArrayType(20)))),

      mAxisymSmallDisplacement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mAxisymSmallDisplacement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mAxisymSmallDisplacement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mAxisymSmallDisplacement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mAxisymSmallDisplacement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),

      mZStrainDriven2p5DSmallDisplacement2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mZStrainDriven2p5DSmallDisplacement2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mZStrainDriven2p5DSmallDisplacement2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mZStrainDriven2p5DSmallDisplacement2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mZStrainDriven2p5DSmallDisplacement2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),

      // Adding the Total lagrangian elements
      mTotalLagrangian2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mTotalLagrangian2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangian2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mTotalLagrangian2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mTotalLagrangian2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),
      mTotalLagrangian2D10N(0, Element::GeometryType::Pointer(new Triangle2D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mTotalLagrangian2D15N(0, Element::GeometryType::Pointer(new Triangle2D15<NodeType >(Element::GeometryType::PointsArrayType(15)))),
      mTotalLagrangian3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangian3D5N(0, Element::GeometryType::Pointer(new Pyramid3D5<NodeType >(Element::GeometryType::PointsArrayType(5)))),
      mTotalLagrangian3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mTotalLagrangian3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mTotalLagrangian3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mTotalLagrangian3D13N(0, Element::GeometryType::Pointer(new Pyramid3D13<NodeType >(Element::GeometryType::PointsArrayType(13)))),
      mTotalLagrangian3D15N(0, Element::GeometryType::Pointer(new Prism3D15<NodeType >(Element::GeometryType::PointsArrayType(15)))),
      mTotalLagrangian3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType >(Element::GeometryType::PointsArrayType(20)))),
      mTotalLagrangian3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType >(Element::GeometryType::PointsArrayType(27)))),
      mAxisymTotalLagrangian2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mAxisymTotalLagrangian2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mAxisymTotalLagrangian2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mAxisymTotalLagrangian2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mAxisymTotalLagrangian2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),
      // Adding the Updated lagrangian elements
      mUpdatedLagrangian2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mUpdatedLagrangian2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mUpdatedLagrangian2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mUpdatedLagrangian2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mUpdatedLagrangian2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),
      mUpdatedLagrangian2D10N(0, Element::GeometryType::Pointer(new Triangle2D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mUpdatedLagrangian2D15N(0, Element::GeometryType::Pointer(new Triangle2D15<NodeType >(Element::GeometryType::PointsArrayType(15)))),
      mUpdatedLagrangian3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mUpdatedLagrangian3D5N(0, Element::GeometryType::Pointer(new Pyramid3D5<NodeType >(Element::GeometryType::PointsArrayType(5)))),
      mUpdatedLagrangian3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mUpdatedLagrangian3D8N( 0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mUpdatedLagrangian3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mUpdatedLagrangian3D13N(0, Element::GeometryType::Pointer(new Pyramid3D13<NodeType >(Element::GeometryType::PointsArrayType(13)))),
      mUpdatedLagrangian3D15N(0, Element::GeometryType::Pointer(new Prism3D15<NodeType >(Element::GeometryType::PointsArrayType(15)))),
      mUpdatedLagrangian3D20N(0, Element::GeometryType::Pointer(new Hexahedra3D20<NodeType >(Element::GeometryType::PointsArrayType(20)))),
      mUpdatedLagrangian3D27N(0, Element::GeometryType::Pointer(new Hexahedra3D27<NodeType >(Element::GeometryType::PointsArrayType(27)))),
      mAxisymUpdatedLagrangian2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mAxisymUpdatedLagrangian2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mAxisymUpdatedLagrangian2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mAxisymUpdatedLagrangian2D8N(0, Element::GeometryType::Pointer(new Quadrilateral2D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mAxisymUpdatedLagrangian2D9N(0, Element::GeometryType::Pointer(new Quadrilateral2D9<NodeType >(Element::GeometryType::PointsArrayType(9)))),
      // Adding the bushing element
      mBushingElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      // Adding the spring damper element
      mSpringDamperElement2D(0, Element::GeometryType::Pointer(new Line2D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mSpringDamperElement3D(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      // Adding the adjoint elements
      mAdjointFiniteDifferencingShellThinElement3D3N(0, Element::GeometryType::Pointer(new Triangle3D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mAdjointFiniteDifferenceCrBeamElementLinear3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mAdjointFiniteDifferenceTrussElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mAdjointFiniteDifferenceTrussLinearElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),
      mTotalLagrangianAdjoint2D3N(0, Element::GeometryType::Pointer(new Triangle2D3<NodeType >(Element::GeometryType::PointsArrayType(3)))),
      mTotalLagrangianAdjoint2D4N(0, Element::GeometryType::Pointer(new Quadrilateral2D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangianAdjoint2D6N(0, Element::GeometryType::Pointer(new Triangle2D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mTotalLagrangianAdjoint3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mTotalLagrangianAdjoint3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mAdjointFiniteDifferencingSmallDisplacementElement3D4N(0, Element::GeometryType::Pointer(new Tetrahedra3D4<NodeType >(Element::GeometryType::PointsArrayType(4)))),
      mAdjointFiniteDifferencingSmallDisplacementElement3D6N(0, Element::GeometryType::Pointer(new Prism3D6<NodeType >(Element::GeometryType::PointsArrayType(6)))),
      mAdjointFiniteDifferencingSmallDisplacementElement3D8N(0, Element::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Element::GeometryType::PointsArrayType(8)))),
      mAdjointFiniteDifferencingSmallDisplacementElement3D10N(0, Element::GeometryType::Pointer(new Tetrahedra3D10<NodeType >(Element::GeometryType::PointsArrayType(10)))),
      mAdjointFiniteDifferenceSpringDamperElement3D2N(0, Element::GeometryType::Pointer(new Line3D2<NodeType >(Element::GeometryType::PointsArrayType(2)))),

      /* CONDITIONS */
      // Adding point load conditions
      mPointLoadCondition2D1N(0, Condition::GeometryType::Pointer(new Point2D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mPointLoadCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mPointContactCondition2D1N(0, Condition::GeometryType::Pointer(new Point2D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mRotatingBodyLoadCondition(0, Condition::GeometryType::Pointer(new Hexahedra3D8<NodeType >(Condition::GeometryType::PointsArrayType(8)))),
      mGyroscopicCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mGyroscopicCondition3D2N(0, Condition::GeometryType::Pointer(new Line3D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mAbsorbingBoundaryCondition2D2N(0, Condition::GeometryType::Pointer(new Line2D2<NodeType>(Condition::GeometryType::PointsArrayType(2)))),
      mAbsorbingBoundaryCondition2D3N(0, Condition::GeometryType::Pointer(new Line2D3<NodeType>(Condition::GeometryType::PointsArrayType(3)))),
      mAbsorbingBoundaryCondition3D3N(0, Condition::GeometryType::Pointer(new Triangle3D3<NodeType>(Condition::GeometryType::PointsArrayType(3)))),
      mAbsorbingBoundaryCondition3D4N(0, Condition::GeometryType::Pointer(new Quadrilateral3D4<NodeType>(Condition::GeometryType::PointsArrayType(4)))),
      mAbsorbingBoundaryCondition3D6N(0, Condition::GeometryType::Pointer(new Triangle3D6<NodeType>(Condition::GeometryType::PointsArrayType(6)))),
      mAbsorbingBoundaryCondition3D8N(0, Condition::GeometryType::Pointer(new Quadrilateral3D8<NodeType>(Condition::GeometryType::PointsArrayType(8)))),
      mAbsorbingBoundaryCondition3D9N(0, Condition::GeometryType::Pointer(new Quadrilateral3D9<NodeType>(Condition::GeometryType::PointsArrayType(9)))),
      mPointContactCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mImaginaryPointLoadCondition2D1N(0, Condition::GeometryType::Pointer(new Point2D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mImaginaryPointLoadCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mAxisymPointLoadCondition2D1N(0, Condition::GeometryType::Pointer(new Point2D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      // Adding line load conditions
      mLineLoadCondition2D2N(0, Condition::GeometryType::Pointer(new Line2D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mLineLoadCondition2D3N(0, Condition::GeometryType::Pointer(new Line2D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mLineLoadCondition2D4N(0, Condition::GeometryType::Pointer(new Line2D4<NodeType >(Condition::GeometryType::PointsArrayType(4)))),
      mLineLoadCondition2D5N(0, Condition::GeometryType::Pointer(new Line2D5<NodeType >(Condition::GeometryType::PointsArrayType(5)))),
      mLineLoadCondition3D2N(0, Condition::GeometryType::Pointer(new Line3D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mLineLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Line3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementLineLoadCondition2D2N(0, Condition::GeometryType::Pointer(new Line2D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mSmallDisplacementLineLoadCondition2D3N(0, Condition::GeometryType::Pointer(new Line2D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementLineLoadCondition2D4N(0, Condition::GeometryType::Pointer(new Line2D4<NodeType >(Condition::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementLineLoadCondition2D5N(0, Condition::GeometryType::Pointer(new Line2D5<NodeType >(Condition::GeometryType::PointsArrayType(5)))),
      mSmallDisplacementLineLoadCondition3D2N(0, Condition::GeometryType::Pointer(new Line3D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mSmallDisplacementLineLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Line3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mAxisymLineLoadCondition2D2N(0, Condition::GeometryType::Pointer(new Line2D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mAxisymLineLoadCondition2D3N(0, Condition::GeometryType::Pointer(new Line2D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      // Adding surface load conditions
      mSurfaceLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Triangle3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mSurfaceLoadCondition3D4N(0, Condition::GeometryType::Pointer(new Quadrilateral3D4<NodeType >( Condition::GeometryType::PointsArrayType(4)))),
      mSurfaceLoadCondition3D6N(0, Condition::GeometryType::Pointer(new Triangle3D6<NodeType >(Condition::GeometryType::PointsArrayType(6)))),
      mSurfaceLoadCondition3D8N(0, Condition::GeometryType::Pointer(new Quadrilateral3D8<NodeType >(Condition::GeometryType::PointsArrayType(8)))),
      mSurfaceLoadCondition3D9N(0, Condition::GeometryType::Pointer(new Quadrilateral3D9<NodeType >(Condition::GeometryType::PointsArrayType(9)))),
      mSmallDisplacementSurfaceLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Triangle3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mSmallDisplacementSurfaceLoadCondition3D4N(0, Condition::GeometryType::Pointer(new Quadrilateral3D4<NodeType >( Condition::GeometryType::PointsArrayType(4)))),
      mSmallDisplacementSurfaceLoadCondition3D6N(0, Condition::GeometryType::Pointer(new Triangle3D6<NodeType >(Condition::GeometryType::PointsArrayType(6)))),
      mSmallDisplacementSurfaceLoadCondition3D8N(0, Condition::GeometryType::Pointer(new Quadrilateral3D8<NodeType >(Condition::GeometryType::PointsArrayType(8)))),
      mSmallDisplacementSurfaceLoadCondition3D9N(0, Condition::GeometryType::Pointer(new Quadrilateral3D9<NodeType >(Condition::GeometryType::PointsArrayType(9)))),
      // Adding point moment conditions
      mPointMomentCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),

      // Adding adjoint conditions
      mAdjointSemiAnalyticPointLoadCondition2D1N(0, Condition::GeometryType::Pointer(new Point2D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mAdjointSemiAnalyticPointLoadCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),
      mAdjointSemiAnalyticSurfaceLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Triangle3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mAdjointSemiAnalyticSurfaceLoadCondition3D4N(0, Condition::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Condition::GeometryType::PointsArrayType(4)))),
      mAdjointSemiAnalyticSurfaceLoadCondition3D6N(0, Condition::GeometryType::Pointer(new Triangle3D6<NodeType >(Condition::GeometryType::PointsArrayType(6)))),
      mAdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Triangle3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mAdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D4N(0, Condition::GeometryType::Pointer(new Quadrilateral3D4<NodeType >(Condition::GeometryType::PointsArrayType(4)))),
      mAdjointSemiAnalyticLineLoadCondition3D2N(0, Condition::GeometryType::Pointer(new Line3D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mAdjointSemiAnalyticSmallDisplacementLineLoadCondition3D2N(0, Condition::GeometryType::Pointer(new Line3D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),

      // Adding the displacement-control condition
      mDisplacementControlCondition3D1N(0, Condition::GeometryType::Pointer(new Point3D<NodeType >(Condition::GeometryType::PointsArrayType(1)))),

      // Adding the SBM displacement conditions
      mDisplacementShiftedBoundaryCondition(0, Element::GeometryType::Pointer(new Geometry<Node>())),

      // Adding moving load conditions
      mMovingLoadCondition2D2N(0, Condition::GeometryType::Pointer(new Line2D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mMovingLoadCondition2D3N(0, Condition::GeometryType::Pointer(new Line2D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))),
      mMovingLoadCondition3D2N(0, Condition::GeometryType::Pointer(new Line3D2<NodeType >(Condition::GeometryType::PointsArrayType(2)))),
      mMovingLoadCondition3D3N(0, Condition::GeometryType::Pointer(new Line3D3<NodeType >(Condition::GeometryType::PointsArrayType(3)))){}


void KratosStructuralMechanicsApplication::Register() {
    KRATOS_INFO("") << "    KRATOS   ___|  |                   |                   |\n"
                    << "           \\___ \\  __|  __| |   |  __| __| |   |  __| _` | |\n"
                    << "                 | |   |    |   | (    |   |   | |   (   | |\n"
                    << "           _____/ \\__|_|   \\__,_|\\___|\\__|\\__,_|_|  \\__,_|_| MECHANICS\n"
                    << "Initializing KratosStructuralMechanicsApplication..." << std::endl;

    // General pourpose
    KRATOS_REGISTER_VARIABLE(INTEGRATION_ORDER); // The integration order considered on the element
    KRATOS_REGISTER_VARIABLE(LOCAL_MATERIAL_AXIS_1);
    KRATOS_REGISTER_VARIABLE(LOCAL_MATERIAL_AXIS_2);
    KRATOS_REGISTER_VARIABLE(LOCAL_MATERIAL_AXIS_3);
    KRATOS_REGISTER_VARIABLE(LOCAL_PRESTRESS_AXIS_1);
    KRATOS_REGISTER_VARIABLE(LOCAL_PRESTRESS_AXIS_2);
    KRATOS_REGISTER_VARIABLE(CENTER_OF_GRAVITY);
    KRATOS_REGISTER_VARIABLE(MASS_MOMENT_OF_INERTIA);
    KRATOS_REGISTER_VARIABLE(ELASTICITY_TENSOR);
    KRATOS_REGISTER_VARIABLE(THERMAL_EXPANSION_VECTORS);
    KRATOS_REGISTER_VARIABLE(HOMOGENIZATION_TEMPERATURES);


    // Generalized eigenvalue problem
    KRATOS_REGISTER_VARIABLE(BUILD_LEVEL)
    KRATOS_REGISTER_VARIABLE(EIGENVALUE_VECTOR)
    KRATOS_REGISTER_VARIABLE(EIGENVECTOR_MATRIX)
    KRATOS_REGISTER_VARIABLE(MODAL_MASS_MATRIX)

    // Local approach to fracture
    KRATOS_REGISTER_VARIABLE(WEIBULL_STRESS)
    KRATOS_REGISTER_VARIABLE(VOID_GROWTH_RATIO)

    // Design of reinforced concrete
    KRATOS_REGISTER_VARIABLE(STEEL_AREA_X_TOP)
    KRATOS_REGISTER_VARIABLE(STEEL_AREA_Y_TOP)
    KRATOS_REGISTER_VARIABLE(STEEL_AREA_X_BOTTOM)
    KRATOS_REGISTER_VARIABLE(STEEL_AREA_Y_BOTTOM)
    KRATOS_REGISTER_VARIABLE(SHEAR_STEEL_RATIO)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_ANGLE)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_MARGIN)

    // Fibre sections and force based beams
    KRATOS_REGISTER_VARIABLE(RIGHT_HANDED_CURVATURES)
    KRATOS_REGISTER_VARIABLE(FIBER_STRESS)
    KRATOS_REGISTER_VARIABLE(FIBER_STRAIN)
    KRATOS_REGISTER_VARIABLE(FIBER_TEMPERATURE)
    KRATOS_REGISTER_VARIABLE(FIBER_GEOMETRY)
    KRATOS_REGISTER_VARIABLE(PLASTIC_HINGE_LENGTH)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_STATUS)
    KRATOS_REGISTER_VARIABLE(REINFORCEMENT_COMBINATION)

    // Fatigue
    KRATOS_REGISTER_VARIABLE(FATIGUE_DAMAGE)
    KRATOS_REGISTER_VARIABLE(FATIGUE_INDEX)
    KRATOS_REGISTER_VARIABLE(FREQUENCY)
    KRATOS_REGISTER_VARIABLE(LOSS_FACTOR)
    KRATOS_REGISTER_VARIABLE(DISCRETE_STIFFNESS_MATRIX)
    KRATOS_REGISTER_VARIABLE(DISCRETE_DAMPING_MATRIX)
    KRATOS_REGISTER_VARIABLE(DISCRETE_MASS_MATRIX)
    KRATOS_REGISTER_VARIABLE(SUPERELEMENT_DOFS)
    KRATOS_REGISTER_VARIABLE(SUPERELEMENT_LOAD)
    KRATOS_REGISTER_VARIABLE(SUPERELEMENT_COORDINATES)
    KRATOS_REGISTER_VARIABLE(SUPERELEMENT_NUMBER_OF_MODES)
    KRATOS_REGISTER_VARIABLE(WARPING)
    KRATOS_REGISTER_VARIABLE(WARPING_MOMENT)
    KRATOS_REGISTER_VARIABLE(WARPING_CONSTANT)
    KRATOS_REGISTER_VARIABLE(SHEAR_CENTER_Y)
    KRATOS_REGISTER_VARIABLE(SHEAR_CENTER_Z)
    KRATOS_REGISTER_VARIABLE(WAGNER_COEFFICIENT_Y)
    KRATOS_REGISTER_VARIABLE(WAGNER_COEFFICIENT_Z)
    KRATOS_REGISTER_VARIABLE(DISPLACEMENT_POTENTIAL)
    KRATOS_REGISTER_VARIABLE(REACTION_DISPLACEMENT_POTENTIAL)
    KRATOS_REGISTER_VARIABLE(ACOUSTIC_IMPEDANCE)
    KRATOS_REGISTER_VARIABLE(NONLOCAL_VARIABLE)
    KRATOS_REGISTER_VARIABLE(REACTION_NONLOCAL_VARIABLE)
    KRATOS_REGISTER_VARIABLE(NONLOCAL_MULTIPLIER)
    KRATOS_REGISTER_VARIABLE(REACTION_NONLOCAL_MULTIPLIER)
    KRATOS_REGISTER_VARIABLE(GRADIENT_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(NONLOCAL_PENALTY)
    KRATOS_REGISTER_VARIABLE(THICKNESS_STRETCH)
    KRATOS_REGISTER_VARIABLE(REACTION_THICKNESS_STRETCH)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(RELATIVE_DISPLACEMENT)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(RELATIVE_ROTATION)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(RIGID_OFFSET_FIRST_NODE)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(RIGID_OFFSET_SECOND_NODE)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(FATIGUE_PLANE_NORMAL)
    KRATOS_REGISTER_VARIABLE(FATIGUE_LIFE)
    KRATOS_REGISTER_VARIABLE(VIBRATION_SAFE_AMPLITUDE)
    KRATOS_REGISTER_VARIABLE(MODAL_STIFFNESS_MATRIX)

    // Harmonic analysis
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(DISPLACEMENT_IMAGINARY)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(ROTATION_IMAGINARY)

    // Geometrical
    KRATOS_REGISTER_VARIABLE(AXIAL_FORCE)
    KRATOS_REGISTER_VARIABLE(SHEAR_FORCE)
    KRATOS_REGISTER_VARIABLE(BENDING_MOMENT)
    KRATOS_REGISTER_VARIABLE(SHEAR_FORCE_Y)
    KRATOS_REGISTER_VARIABLE(SHEAR_FORCE_Z)
    KRATOS_REGISTER_VARIABLE(BENDING_MOMENT_X)
    KRATOS_REGISTER_VARIABLE(BENDING_MOMENT_Y)
    KRATOS_REGISTER_VARIABLE(BENDING_MOMENT_Z)
    KRATOS_REGISTER_VARIABLE(SHEAR_STRAIN_Y)
    KRATOS_REGISTER_VARIABLE(SHEAR_STRAIN_Z)
    KRATOS_REGISTER_VARIABLE(BENDING_STRAIN_X)
    KRATOS_REGISTER_VARIABLE(BENDING_STRAIN_Y)
    KRATOS_REGISTER_VARIABLE(BENDING_STRAIN_Z)
    KRATOS_REGISTER_VARIABLE(AXIAL_STRAIN)
    KRATOS_REGISTER_VARIABLE(SHEAR_STRAIN)
    KRATOS_REGISTER_VARIABLE(BENDING_STRAIN)
    KRATOS_REGISTER_VARIABLE(INITIAL_GEOMETRIC_CURVATURE)
    KRATOS_REGISTER_VARIABLE(AREA)
    KRATOS_REGISTER_VARIABLE(IT)
    KRATOS_REGISTER_VARIABLE(IY)
    KRATOS_REGISTER_VARIABLE(IZ)
    KRATOS_REGISTER_VARIABLE(CROSS_AREA)
    KRATOS_REGISTER_VARIABLE(MEAN_RADIUS)
    KRATOS_REGISTER_VARIABLE(SECTION_SIDES)
    KRATOS_REGISTER_VARIABLE(GEOMETRIC_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(LOCAL_ELEMENT_ORIENTATION)
    KRATOS_REGISTER_VARIABLE(MATERIAL_ORIENTATION_ANGLE)
    KRATOS_REGISTER_VARIABLE(CONDENSED_DOF_LIST)
    KRATOS_REGISTER_VARIABLE(DRILLING_DOFS_CONTRIBUTION_FACTOR)

    // Truss generalized variables
    KRATOS_REGISTER_VARIABLE(TRUSS_PRESTRESS_PK2)
    KRATOS_REGISTER_VARIABLE(HARDENING_MODULUS_1D)
    KRATOS_REGISTER_VARIABLE(TANGENT_MODULUS)
    KRATOS_REGISTER_VARIABLE(PLASTIC_ALPHA)

    // Beam generalized variables
    KRATOS_REGISTER_VARIABLE(AREA_EFFECTIVE_Y)
    KRATOS_REGISTER_VARIABLE(AREA_EFFECTIVE_Z)
    KRATOS_REGISTER_VARIABLE(INERTIA_ROT_Y)
    KRATOS_REGISTER_VARIABLE(INERTIA_ROT_Z)
    KRATOS_REGISTER_VARIABLE(LOCAL_AXES_VECTOR)
    KRATOS_REGISTER_VARIABLE(TORSIONAL_INERTIA)
    KRATOS_REGISTER_VARIABLE(I22)
    KRATOS_REGISTER_VARIABLE(I33)
    KRATOS_REGISTER_VARIABLE(LUMPED_MASS_ROTATION_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(BEAM_INITIAL_STRAIN_VECTOR)
    KRATOS_REGISTER_VARIABLE(BEAM_PRESTRESS_PK2)


    // semi rigid beam variables
    KRATOS_REGISTER_VARIABLE(ROTATIONAL_STIFFNESS_AXIS_2)
    KRATOS_REGISTER_VARIABLE(ROTATIONAL_STIFFNESS_AXIS_3)

    //  Shell generalized variables
    KRATOS_REGISTER_VARIABLE(STENBERG_SHEAR_STABILIZATION_SUITABLE)
    KRATOS_REGISTER_VARIABLE(SHELL_OFFSET)
    KRATOS_REGISTER_VARIABLE(SHELL_STRAIN)
    KRATOS_REGISTER_VARIABLE(SHELL_FORCE)
    KRATOS_REGISTER_VARIABLE(SHELL_STRAIN_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_FORCE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_CURVATURE)
    KRATOS_REGISTER_VARIABLE(SHELL_CURVATURE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_MOMENT)
    KRATOS_REGISTER_VARIABLE(SHELL_SHEAR)
    KRATOS_REGISTER_VARIABLE(SHELL_MOMENT_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_STRESS_TOP_SURFACE)
    KRATOS_REGISTER_VARIABLE(SHELL_STRESS_TOP_SURFACE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_STRESS_MIDDLE_SURFACE)
    KRATOS_REGISTER_VARIABLE(SHELL_STRESS_MIDDLE_SURFACE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_STRESS_BOTTOM_SURFACE)
    KRATOS_REGISTER_VARIABLE(SHELL_STRESS_BOTTOM_SURFACE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(VON_MISES_STRESS_TOP_SURFACE)
    KRATOS_REGISTER_VARIABLE(VON_MISES_STRESS_MIDDLE_SURFACE)
    KRATOS_REGISTER_VARIABLE(VON_MISES_STRESS_BOTTOM_SURFACE)
    KRATOS_REGISTER_VARIABLE(SHEAR_ANGLE)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_STRESS_BOTTOM_SURFACE)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_STRESS_TOP_SURFACE)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_STRESS_BOTTOM_SURFACE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_STRESS_TOP_SURFACE_GLOBAL)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_4PLY_THROUGH_THICKNESS)
    KRATOS_REGISTER_VARIABLE(TSAI_WU_RESERVE_FACTOR)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_LAMINA_STRENGTHS)

    // Energy
    KRATOS_REGISTER_VARIABLE(ENERGY_DAMPING_DISSIPATION)

    // Shell energies
    KRATOS_REGISTER_VARIABLE(SHELL_ELEMENT_MEMBRANE_ENERGY)
    KRATOS_REGISTER_VARIABLE(SHELL_ELEMENT_BENDING_ENERGY)
    KRATOS_REGISTER_VARIABLE(SHELL_ELEMENT_SHEAR_ENERGY)
    KRATOS_REGISTER_VARIABLE(SHELL_ELEMENT_MEMBRANE_ENERGY_FRACTION)
    KRATOS_REGISTER_VARIABLE(SHELL_ELEMENT_BENDING_ENERGY_FRACTION)
    KRATOS_REGISTER_VARIABLE(SHELL_ELEMENT_SHEAR_ENERGY_FRACTION)

    // Prestresse membrane generalized vairiables
    KRATOS_REGISTER_VARIABLE( MEMBRANE_PRESTRESS )
    KRATOS_REGISTER_VARIABLE( PRESTRESS_VECTOR )
    KRATOS_REGISTER_VARIABLE( PRESTRESS_AXIS_1_GLOBAL )
    KRATOS_REGISTER_VARIABLE( PRESTRESS_AXIS_2_GLOBAL )
    KRATOS_REGISTER_VARIABLE( PRESTRESS_AXIS_1 )
    KRATOS_REGISTER_VARIABLE( PRESTRESS_AXIS_2 )
    KRATOS_REGISTER_VARIABLE( PROJECTION_TYPE_COMBO )
    KRATOS_REGISTER_VARIABLE( PRINCIPAL_CAUCHY_STRESS_VECTOR )
    KRATOS_REGISTER_VARIABLE( PRINCIPAL_PK2_STRESS_VECTOR )

    // Mixed formulations generalized variables
    KRATOS_REGISTER_VARIABLE( REACTION_STRAIN )
    KRATOS_REGISTER_SYMMETRIC_3D_TENSOR_VARIABLE_WITH_COMPONENTS( REACTION_STRAIN_VECTOR )

    // Formfinding
    KRATOS_REGISTER_VARIABLE(LAMBDA_MAX)
    KRATOS_REGISTER_VARIABLE(IS_FORMFINDING)
    KRATOS_REGISTER_VARIABLE(BASE_REF_1)
    KRATOS_REGISTER_VARIABLE(BASE_REF_2)

    // Cross section
    KRATOS_REGISTER_VARIABLE(SHELL_CROSS_SECTION_OUTPUT_PLY_ID)
    KRATOS_REGISTER_VARIABLE(SHELL_CROSS_SECTION_OUTPUT_PLY_LOCATION)
    KRATOS_REGISTER_VARIABLE(SHELL_ORTHOTROPIC_LAYERS)

    // Nodal stiffness
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_INITIAL_DISPLACEMENT)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_DISPLACEMENT_STIFFNESS)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_INITIAL_ROTATION)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_ROTATIONAL_STIFFNESS)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_DAMPING_RATIO)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_ROTATIONAL_DAMPING_RATIO)

    // For explicit central difference scheme
    KRATOS_REGISTER_VARIABLE(MASS_FACTOR)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(MIDDLE_VELOCITY)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(MIDDLE_ANGULAR_VELOCITY)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(FRACTIONAL_ACCELERATION)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(FRACTIONAL_ANGULAR_ACCELERATION)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_INERTIA)
    KRATOS_REGISTER_VARIABLE(NODAL_DISPLACEMENT_DAMPING)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_ROTATION_DAMPING)

    // CONDITIONS
    /* Moment condition */
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(POINT_MOMENT)

    // Adding the SPRISM EAS variables
    KRATOS_REGISTER_VARIABLE(ALPHA_EAS);
    KRATOS_REGISTER_VARIABLE(CONSIDER_IMPLICIT_EAS_SPRISM_ELEMENT);
    KRATOS_REGISTER_VARIABLE(CONSIDER_TOTAL_LAGRANGIAN_SPRISM_ELEMENT);
    KRATOS_REGISTER_VARIABLE(PURE_EXPLICIT_RHS_COMPUTATION);

    // Reset equations ids "flag"
    KRATOS_REGISTER_VARIABLE(RESET_EQUATION_IDS);

    // Adding the SPRISM additional variables
    KRATOS_REGISTER_VARIABLE(ANG_ROT);

    // Adding the SPRISM variable to deactivate the quadratic interpolation
    KRATOS_REGISTER_VARIABLE(CONSIDER_QUADRATIC_SPRISM_ELEMENT);

    // Strain measures
    KRATOS_REGISTER_VARIABLE(HENCKY_STRAIN_VECTOR);
    KRATOS_REGISTER_VARIABLE(HENCKY_STRAIN_TENSOR);

    KRATOS_REGISTER_VARIABLE(VON_MISES_STRESS)

    KRATOS_REGISTER_VARIABLE(REFERENCE_DEFORMATION_GRADIENT);
    KRATOS_REGISTER_VARIABLE(REFERENCE_DEFORMATION_GRADIENT_DETERMINANT);

    // Rayleigh variables
    KRATOS_REGISTER_VARIABLE(RAYLEIGH_ALPHA)
    KRATOS_REGISTER_VARIABLE(RAYLEIGH_BETA)

    // System damping
    KRATOS_REGISTER_VARIABLE(SYSTEM_DAMPING_RATIO)
    KRATOS_REGISTER_VARIABLE(SECOND_SYSTEM_DAMPING_RATIO)

    // Nodal load variables
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(POINT_LOAD)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(POINT_LOAD_IMAGINARY)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(LINE_LOAD)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(SURFACE_LOAD)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(MOVING_LOAD)
    KRATOS_REGISTER_VARIABLE(MOVING_LOAD_LOCAL_DISTANCE)
    KRATOS_REGISTER_VARIABLE(MOTION_TYPE)

    // Condition load variables
    KRATOS_REGISTER_VARIABLE(POINT_LOADS_VECTOR)
    KRATOS_REGISTER_VARIABLE(LINE_LOADS_VECTOR)
    KRATOS_REGISTER_VARIABLE(SURFACE_LOADS_VECTOR)
    KRATOS_REGISTER_VARIABLE(MOVING_LOADS_VECTOR)
    KRATOS_REGISTER_VARIABLE(POSITIVE_FACE_PRESSURES_VECTOR)
    KRATOS_REGISTER_VARIABLE(NEGATIVE_FACE_PRESSURES_VECTOR)

    // Displacement-Control variables
    KRATOS_REGISTER_VARIABLE(LOAD_FACTOR)
    KRATOS_REGISTER_VARIABLE(PRESCRIBED_DISPLACEMENT)

    // Response function variables
    KRATOS_REGISTER_VARIABLE(RESPONSE_VALUE)

    // Adjoint variables
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(ADJOINT_DISPLACEMENT)
    KRATOS_REGISTER_VARIABLE(ADJOINT_PARTICULAR_DISPLACEMENT)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(ADJOINT_ROTATION)
    KRATOS_REGISTER_VARIABLE(PERTURBATION_SIZE)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(ADJOINT_CURVATURE)
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(ADJOINT_STRAIN)
    KRATOS_REGISTER_VARIABLE(ADAPT_PERTURBATION_SIZE)

    // Variables for output of sensitivities
    KRATOS_REGISTER_VARIABLE( CROSS_AREA_SENSITIVITY );
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS( POINT_LOAD_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( I22_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( I33_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( THICKNESS_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( THICKNESS_EFFECTIVE_Y );
    KRATOS_REGISTER_VARIABLE( YOUNG_MODULUS_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( AREA_EFFECTIVE_Y_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( AREA_EFFECTIVE_Z_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( IS_ADJOINT );
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_DISPLACEMENT_STIFFNESS_SENSITIVITY);
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS(NODAL_ROTATIONAL_STIFFNESS_SENSITIVITY);
    KRATOS_REGISTER_VARIABLE( TEMPERATURE_SENSITIVITY );
    KRATOS_REGISTER_VARIABLE( PRESSURE_SENSITIVITY );

    // Variables to for computing parts of sensitivity analysis
    KRATOS_REGISTER_VARIABLE( TRACED_STRESS_TYPE );
    KRATOS_REGISTER_VARIABLE( STRESS_DISP_DERIV_ON_GP );
    KRATOS_REGISTER_VARIABLE( STRESS_DISP_DERIV_ON_NODE);
    KRATOS_REGISTER_VARIABLE( STRESS_DESIGN_DERIVATIVE_ON_GP );
    KRATOS_REGISTER_VARIABLE( STRESS_DESIGN_DERIVATIVE_ON_NODE);
    KRATOS_REGISTER_VARIABLE( STRESS_ON_GP  );
    KRATOS_REGISTER_VARIABLE( STRESS_ON_NODE  );
    KRATOS_REGISTER_VARIABLE( DESIGN_VARIABLE_NAME );

    // for DEM-FEM 2D
    KRATOS_REGISTER_VARIABLE(IMPOSED_Z_STRAIN_VALUE)
    KRATOS_REGISTER_VARIABLE(IMPOSED_Z_STRAIN_OPTION)

    // Unbonded tendons
    KRATOS_REGISTER_VARIABLE(TENDON_SLIP)
    KRATOS_REGISTER_VARIABLE(TENDON_SLIP_REACTION)
    KRATOS_REGISTER_VARIABLE(TENDON_INTERFACE_FORCE)
    KRATOS_REGISTER_VARIABLE(TENDON_WOBBLE_COEFFICIENT)
    KRATOS_REGISTER_VARIABLE(TENDON_SHEATH_STIFFNESS)
    KRATOS_REGISTER_VARIABLE(TENDON_END_FORCES)

    // Phase field of fracture
    KRATOS_REGISTER_VARIABLE( CRACK_PHASE_FIELD )
    KRATOS_REGISTER_VARIABLE( REACTION_CRACK_PHASE_FIELD )
    KRATOS_REGISTER_VARIABLE( CRACK_DRIVING_ENERGY )
    KRATOS_REGISTER_VARIABLE( CRACK_DRIVING_ENERGY_HISTORY )
    KRATOS_REGISTER_VARIABLE( CRACK_SURFACE_ENERGY )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_MODEL )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_SOFTENING )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_ENERGY_SPLIT )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_HYBRID_FORMULATION )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_LENGTH_SCALE )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_TENSILE_STRENGTH )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_RESIDUAL_STIFFNESS )
    KRATOS_REGISTER_VARIABLE( PHASE_FIELD_VISCOSITY )

    // Boundaries that absorb waves
    KRATOS_REGISTER_VARIABLE( ABSORBING_BOUNDARY_THICKNESS )
    KRATOS_REGISTER_VARIABLE( ABSORBING_BOUNDARY_FLUID_MODULUS )
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS( PML_STRETCHING )
    KRATOS_REGISTER_3D_VARIABLE_WITH_COMPONENTS( PML_ATTENUATION )

    //Register the truss element
    KRATOS_REGISTER_ELEMENT("TrussElement3D2N", mTrussElement3D2N)
    KRATOS_REGISTER_ELEMENT("TrussLinearElement3D2N", mTrussLinearElement3D2N)
    KRATOS_REGISTER_ELEMENT("CableElement3D2N", mCableElement3D2N)
    KRATOS_REGISTER_ELEMENT("UnbondedTendonElement2D3N", mUnbondedTendonElement2D3N)
    KRATOS_REGISTER_ELEMENT("UnbondedTendonElement3D3N", mUnbondedTendonElement3D3N)
    KRATOS_REGISTER_ELEMENT("EmbeddedBeamInterfaceElement2D1N", mEmbeddedBeamInterfaceElement2D1N)
    KRATOS_REGISTER_ELEMENT("EmbeddedBeamInterfaceElement2D2N", mEmbeddedBeamInterfaceElement2D2N)
    KRATOS_REGISTER_ELEMENT("EmbeddedBeamInterfaceElement3D1N", mEmbeddedBeamInterfaceElement3D1N)
    KRATOS_REGISTER_ELEMENT("EmbeddedBeamInterfaceElement3D2N", mEmbeddedBeamInterfaceElement3D2N)
    KRATOS_REGISTER_ELEMENT("DiscreteElement3D1N", mDiscreteElement3D1N)
    KRATOS_REGISTER_ELEMENT("DiscreteElement3D2N", mDiscreteElement3D2N)
    KRATOS_REGISTER_ELEMENT("LargeRotationDiscreteElement3D1N", mLargeRotationDiscreteElement3D1N)
    KRATOS_REGISTER_ELEMENT("Superelement", mSuperelement)
    KRATOS_REGISTER_ELEMENT("LargeRotationDiscreteElement3D2N", mLargeRotationDiscreteElement3D2N)
    KRATOS_REGISTER_ELEMENT("LinearTrussElement2D2N", mLinearTrussElement2D2N)
    KRATOS_REGISTER_ELEMENT("LinearTrussElement2D3N", mLinearTrussElement2D3N)
    KRATOS_REGISTER_ELEMENT("LinearTrussElement3D2N", mLinearTrussElement3D2N)
    KRATOS_REGISTER_ELEMENT("LinearTrussElement3D3N", mLinearTrussElement3D3N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianTrussElement2D2N", mTotalLagrangianTrussElement2D2N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianTrussElement3D2N", mTotalLagrangianTrussElement3D2N)

    // Register the beam element
    KRATOS_REGISTER_ELEMENT("CrBeamElement3D2N", mCrBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("CrLinearBeamElement3D2N", mCrLinearBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("CrBeamElement2D2N", mCrBeamElement2D2N)
    KRATOS_REGISTER_ELEMENT("CrLinearBeamElement2D2N", mCrLinearBeamElement2D2N)
    KRATOS_REGISTER_ELEMENT("LinearTimoshenkoBeamElement2D2N", mLinearTimoshenkoBeamElement2D2N)
    KRATOS_REGISTER_ELEMENT("NonLinearTimoshenkoBeamElement2D2N", mNonLinearTimoshenkoBeamElement2D2N)
    KRATOS_REGISTER_ELEMENT("LinearTimoshenkoBeamElement3D2N", mLinearTimoshenkoBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("NonLinearTimoshenkoBeamElement3D2N", mNonLinearTimoshenkoBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("ForceBasedBeamElement2D2N", mForceBasedBeamElement2D2N)
    KRATOS_REGISTER_ELEMENT("ForceBasedBeamElement3D2N", mForceBasedBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("WarpingBeamElement3D2N", mWarpingBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("LargeRotationWarpingBeamElement3D2N", mLargeRotationWarpingBeamElement3D2N)
    KRATOS_REGISTER_ELEMENT("LinearTimoshenkoBeamElement2D3N", mLinearTimoshenkoBeamElement2D3N)
    KRATOS_REGISTER_ELEMENT("LinearTimoshenkoCurvedBeamElement2D3N", mLinearTimoshenkoCurvedBeamElement2D3N)
    KRATOS_REGISTER_ELEMENT("LinearTimoshenkoCurvedBeamElement3D3N", mLinearTimoshenkoCurvedBeamElement3D3N)

    //Register the shells elements
    KRATOS_REGISTER_ELEMENT("IsotropicShellElement3D3N", mIsotropicShellElement3D3N)
    KRATOS_REGISTER_ELEMENT("MITCThickShellElement3D4N", mMITCThickShellElement3D4N)
    KRATOS_REGISTER_ELEMENT("MITCThickShellCorotationalElement3D4N", mMITCThickShellCorotationalElement3D4N)

    // deprecated names
    KRATOS_REGISTER_ELEMENT("ShellThickElement3D4N", mShellThickElement3D4N) // It uses MITC
    KRATOS_REGISTER_ELEMENT("ShellThickElementCorotational3D4N", mShellThickCorotationalElement3D4N) // It uses MITC

    // Deprecated elements, to be removed by Dec 2026
    KRATOS_REGISTER_ELEMENT("LegacyThickShellElement3D4N", mLegacyThickShellElement3D4N)
    KRATOS_REGISTER_ELEMENT("LegacyThickShellCorotationalElement3D4N", mLegacyThickShellCorotationalElement3D4N)

    KRATOS_REGISTER_ELEMENT("ShellThinElementCorotational3D4N", mShellThinCorotationalElement3D4N)
    KRATOS_REGISTER_ELEMENT("ShellThinElement3D3N", mShellThinElement3D3N)
    KRATOS_REGISTER_ELEMENT("ShellThickElementCorotational3D3N", mShellThickCorotationalElement3D3N)
    KRATOS_REGISTER_ELEMENT("ShellThinElementCorotational3D3N", mShellThinCorotationalElement3D3N)

    KRATOS_REGISTER_ELEMENT("CSDSG3ThickShellLinearElement3D3N", mCSDSG3ThickShellLinearElement3D3N)
    KRATOS_REGISTER_ELEMENT("CSDSG3ThickShellCorotationalElement3D3N", mCSDSG3ThickShellCorotationalElement3D3N)

    // Register the membrane element
    KRATOS_REGISTER_ELEMENT("MembraneElement3D4N", mMembraneElement3D4N)
    KRATOS_REGISTER_ELEMENT("MembraneElement3D3N", mMembraneElement3D3N)
    KRATOS_REGISTER_ELEMENT("MembraneElement2D2N", mMembraneElement2D2N)

    // Register the SPRISM element
    KRATOS_REGISTER_ELEMENT("SolidShellElementSprism3D6N", mSolidShellElementSprism3D6N);

    // Register the nodal concentrated element
    KRATOS_REGISTER_ELEMENT("NodalConcentratedDampedElement3D1N", mNodalConcentratedDampedElement3D1N);
    KRATOS_REGISTER_ELEMENT("NodalConcentratedElement2D1N", mNodalConcentratedElement2D1N);
    KRATOS_REGISTER_ELEMENT("NodalConcentratedDampedElement2D1N", mNodalConcentratedDampedElement2D1N);
    KRATOS_REGISTER_ELEMENT("NodalConcentratedElement3D1N", mNodalConcentratedElement3D1N);

    // Register mass elements
    KRATOS_REGISTER_ELEMENT("LineMassElement3D2N",    mLineMassElement3D2N);
    KRATOS_REGISTER_ELEMENT("SurfaceMassElement3D3N", mSurfaceMassElement3D3N);
    KRATOS_REGISTER_ELEMENT("SurfaceMassElement3D4N", mSurfaceMassElement3D4N);

    // SOLID ELEMENTS
    // Small displacement elements
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D3N", mSmallDisplacement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D4N", mSmallDisplacement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D6N", mSmallDisplacement2D6N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D8N", mSmallDisplacement2D8N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D9N", mSmallDisplacement2D9N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D10N", mSmallDisplacement2D10N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement2D15N", mSmallDisplacement2D15N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D4N", mSmallDisplacement3D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D5N", mSmallDisplacement3D5N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D6N", mSmallDisplacement3D6N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D8N", mSmallDisplacement3D8N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D10N", mSmallDisplacement3D10N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D13N", mSmallDisplacement3D13N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D15N", mSmallDisplacement3D15N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D20N", mSmallDisplacement3D20N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementElement3D27N", mSmallDisplacement3D27N)

    KRATOS_REGISTER_ELEMENT("SmallDisplacementShiftedBoundaryElement2D3N", mSmallDisplacementShiftedBoundaryElement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementShiftedBoundaryElement3D4N", mSmallDisplacementShiftedBoundaryElement3D4N)

    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainElement2D3N", mSmallDisplacementMixedVolumetricStrainElement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainElement2D4N", mSmallDisplacementMixedVolumetricStrainElement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainElement3D4N", mSmallDisplacementMixedVolumetricStrainElement3D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainElement3D8N", mSmallDisplacementMixedVolumetricStrainElement3D8N)

    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssElement2D3N", mSmallDisplacementMixedVolumetricStrainOssElement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssElement2D4N", mSmallDisplacementMixedVolumetricStrainOssElement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssElement3D4N", mSmallDisplacementMixedVolumetricStrainOssElement3D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssElement3D8N", mSmallDisplacementMixedVolumetricStrainOssElement3D8N)

    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssNonLinearElement2D3N", mSmallDisplacementMixedVolumetricStrainOssNonLinearElement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssNonLinearElement2D4N", mSmallDisplacementMixedVolumetricStrainOssNonLinearElement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssNonLinearElement3D4N", mSmallDisplacementMixedVolumetricStrainOssNonLinearElement3D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedVolumetricStrainOssNonLinearElement3D8N", mSmallDisplacementMixedVolumetricStrainOssNonLinearElement3D8N)

    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedStrainElement2D3N", mSmallDisplacementMixedStrainElement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedStrainElement2D4N", mSmallDisplacementMixedStrainElement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedStrainElement3D4N", mSmallDisplacementMixedStrainElement3D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedStrainElement3D8N", mSmallDisplacementMixedStrainElement3D8N)

    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedVolumetricStrainElement2D3N", mTotalLagrangianMixedVolumetricStrainElement2D3N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedVolumetricStrainElement3D4N", mTotalLagrangianMixedVolumetricStrainElement3D4N)

    KRATOS_REGISTER_ELEMENT("TotalLagrangianQ1P0MixedElement2D3N", mTotalLagrangianQ1P0MixedElement2D3N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianQ1P0MixedElement2D4N", mTotalLagrangianQ1P0MixedElement2D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianQ1P0MixedElement3D4N", mTotalLagrangianQ1P0MixedElement3D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianQ1P0MixedElement3D10N", mTotalLagrangianQ1P0MixedElement3D10N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianQ1P0MixedElement3D8N", mTotalLagrangianQ1P0MixedElement3D8N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianQ1P0MixedElement3D20N", mTotalLagrangianQ1P0MixedElement3D20N)

    KRATOS_REGISTER_ELEMENT("SmallDisplacementBbarElement2D4N", mSmallDisplacementBbar2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementBbarElement3D8N", mSmallDisplacementBbar3D8N)

    // Phase field of fracture
    KRATOS_REGISTER_ELEMENT("MicroDilationElement2D6N", mMicroDilationElement2D6N)
    KRATOS_REGISTER_ELEMENT("MicroDilationElement2D8N", mMicroDilationElement2D8N)
    KRATOS_REGISTER_ELEMENT("MicroDilationElement2D9N", mMicroDilationElement2D9N)
    KRATOS_REGISTER_ELEMENT("MicroDilationElement3D10N", mMicroDilationElement3D10N)
    KRATOS_REGISTER_ELEMENT("MicroDilationElement3D20N", mMicroDilationElement3D20N)
    KRATOS_REGISTER_ELEMENT("MicroDilationElement3D27N", mMicroDilationElement3D27N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement2D3N", mSmallDisplacementMixedUPThetaElement2D3N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement2D4N", mSmallDisplacementMixedUPThetaElement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement2D6N", mSmallDisplacementMixedUPThetaElement2D6N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement2D8N", mSmallDisplacementMixedUPThetaElement2D8N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement2D9N", mSmallDisplacementMixedUPThetaElement2D9N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement3D4N", mSmallDisplacementMixedUPThetaElement3D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement3D6N", mSmallDisplacementMixedUPThetaElement3D6N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement3D8N", mSmallDisplacementMixedUPThetaElement3D8N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement3D10N", mSmallDisplacementMixedUPThetaElement3D10N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement3D20N", mSmallDisplacementMixedUPThetaElement3D20N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementMixedUPThetaElement3D27N", mSmallDisplacementMixedUPThetaElement3D27N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement2D3N", mTotalLagrangianMixedUPThetaElement2D3N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement2D4N", mTotalLagrangianMixedUPThetaElement2D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement2D6N", mTotalLagrangianMixedUPThetaElement2D6N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement2D8N", mTotalLagrangianMixedUPThetaElement2D8N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement2D9N", mTotalLagrangianMixedUPThetaElement2D9N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement3D4N", mTotalLagrangianMixedUPThetaElement3D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement3D6N", mTotalLagrangianMixedUPThetaElement3D6N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement3D8N", mTotalLagrangianMixedUPThetaElement3D8N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement3D10N", mTotalLagrangianMixedUPThetaElement3D10N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement3D20N", mTotalLagrangianMixedUPThetaElement3D20N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianMixedUPThetaElement3D27N", mTotalLagrangianMixedUPThetaElement3D27N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement2D3N", mPhaseFieldDamageElement2D3N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement2D4N", mPhaseFieldDamageElement2D4N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement2D6N", mPhaseFieldDamageElement2D6N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement2D8N", mPhaseFieldDamageElement2D8N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement2D9N", mPhaseFieldDamageElement2D9N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement3D4N", mPhaseFieldDamageElement3D4N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement3D6N", mPhaseFieldDamageElement3D6N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement3D8N", mPhaseFieldDamageElement3D8N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement3D10N", mPhaseFieldDamageElement3D10N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement3D20N", mPhaseFieldDamageElement3D20N)
    KRATOS_REGISTER_ELEMENT("PhaseFieldDamageElement3D27N", mPhaseFieldDamageElement3D27N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement2D3N", mPerfectlyMatchedLayerElement2D3N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement2D4N", mPerfectlyMatchedLayerElement2D4N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement2D6N", mPerfectlyMatchedLayerElement2D6N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement2D8N", mPerfectlyMatchedLayerElement2D8N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement2D9N", mPerfectlyMatchedLayerElement2D9N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement3D4N", mPerfectlyMatchedLayerElement3D4N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement3D6N", mPerfectlyMatchedLayerElement3D6N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement3D8N", mPerfectlyMatchedLayerElement3D8N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement3D10N", mPerfectlyMatchedLayerElement3D10N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement3D20N", mPerfectlyMatchedLayerElement3D20N)
    KRATOS_REGISTER_ELEMENT("PerfectlyMatchedLayerElement3D27N", mPerfectlyMatchedLayerElement3D27N)

    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementElement2D3N", mAxisymSmallDisplacement2D3N)
    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementElement2D4N", mAxisymSmallDisplacement2D4N)
    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementElement2D6N", mAxisymSmallDisplacement2D6N)
    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementElement2D8N", mAxisymSmallDisplacement2D8N)
    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementElement2D9N", mAxisymSmallDisplacement2D9N)

    KRATOS_REGISTER_ELEMENT("ZStrainDriven2p5DSmallDisplacementElement2D3N", mZStrainDriven2p5DSmallDisplacement2D3N)
    KRATOS_REGISTER_ELEMENT("ZStrainDriven2p5DSmallDisplacementElement2D4N", mZStrainDriven2p5DSmallDisplacement2D4N)

    // Interfaces
    KRATOS_REGISTER_ELEMENT("SmallDisplacementCohesiveElement2D4N", mSmallDisplacementCohesiveElement2D4N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementCohesiveElement2D6N", mSmallDisplacementCohesiveElement2D6N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementCohesiveElement3D6N", mSmallDisplacementCohesiveElement3D6N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementCohesiveElement3D8N", mSmallDisplacementCohesiveElement3D8N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementCohesiveElement3D12N", mSmallDisplacementCohesiveElement3D12N)
    KRATOS_REGISTER_ELEMENT("SmallDisplacementCohesiveElement3D16N", mSmallDisplacementCohesiveElement3D16N)
    KRATOS_REGISTER_ELEMENT("LargeRotationCohesiveElement2D4N", mLargeRotationCohesiveElement2D4N)
    KRATOS_REGISTER_ELEMENT("LargeRotationCohesiveElement2D6N", mLargeRotationCohesiveElement2D6N)
    KRATOS_REGISTER_ELEMENT("LargeRotationCohesiveElement3D6N", mLargeRotationCohesiveElement3D6N)
    KRATOS_REGISTER_ELEMENT("LargeRotationCohesiveElement3D8N", mLargeRotationCohesiveElement3D8N)
    KRATOS_REGISTER_ELEMENT("LargeRotationCohesiveElement3D12N", mLargeRotationCohesiveElement3D12N)
    KRATOS_REGISTER_ELEMENT("LargeRotationCohesiveElement3D16N", mLargeRotationCohesiveElement3D16N)
    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementCohesiveElement2D4N", mAxisymSmallDisplacementCohesiveElement2D4N)
    KRATOS_REGISTER_ELEMENT("AxisymSmallDisplacementCohesiveElement2D6N", mAxisymSmallDisplacementCohesiveElement2D6N)
    Serializer::Register("DoubleSidedInterfaceGeometry2D6N", DoubleSidedInterfaceGeometry<Line2D3<Node>, 3>(Element::GeometryType::PointsArrayType(6)));
    Serializer::Register("DoubleSidedInterfaceGeometry3D12N", DoubleSidedInterfaceGeometry<Triangle3D6<Node>, 6>(Element::GeometryType::PointsArrayType(12)));
    Serializer::Register("DoubleSidedInterfaceGeometry3D16N", DoubleSidedInterfaceGeometry<Quadrilateral3D8<Node>, 8>(Element::GeometryType::PointsArrayType(16)));
    KRATOS_REGISTER_ELEMENT("ZStrainDriven2p5DSmallDisplacementElement2D6N", mZStrainDriven2p5DSmallDisplacement2D6N)
    KRATOS_REGISTER_ELEMENT("ZStrainDriven2p5DSmallDisplacementElement2D8N", mZStrainDriven2p5DSmallDisplacement2D8N)
    KRATOS_REGISTER_ELEMENT("ZStrainDriven2p5DSmallDisplacementElement2D9N", mZStrainDriven2p5DSmallDisplacement2D9N)

    // Total lagrangian elements
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D3N", mTotalLagrangian2D3N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D4N", mTotalLagrangian2D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D6N", mTotalLagrangian2D6N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D8N", mTotalLagrangian2D8N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D9N", mTotalLagrangian2D9N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D10N", mTotalLagrangian2D10N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement2D15N", mTotalLagrangian2D15N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D4N", mTotalLagrangian3D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D5N", mTotalLagrangian3D5N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D6N", mTotalLagrangian3D6N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D8N", mTotalLagrangian3D8N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D10N", mTotalLagrangian3D10N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D13N", mTotalLagrangian3D13N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D15N", mTotalLagrangian3D15N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D20N", mTotalLagrangian3D20N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianElement3D27N", mTotalLagrangian3D27N)

    KRATOS_REGISTER_ELEMENT("AxisymTotalLagrangianElement2D3N", mAxisymTotalLagrangian2D3N)
    KRATOS_REGISTER_ELEMENT("AxisymTotalLagrangianElement2D4N", mAxisymTotalLagrangian2D4N)
    KRATOS_REGISTER_ELEMENT("AxisymTotalLagrangianElement2D6N", mAxisymTotalLagrangian2D6N)
    KRATOS_REGISTER_ELEMENT("AxisymTotalLagrangianElement2D8N", mAxisymTotalLagrangian2D8N)
    KRATOS_REGISTER_ELEMENT("AxisymTotalLagrangianElement2D9N", mAxisymTotalLagrangian2D9N)

    // Updated lagrangian elements
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D3N", mUpdatedLagrangian2D3N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D4N", mUpdatedLagrangian2D4N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D6N", mUpdatedLagrangian2D6N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D8N", mUpdatedLagrangian2D8N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D9N", mUpdatedLagrangian2D9N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D10N", mUpdatedLagrangian2D10N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement2D15N", mUpdatedLagrangian2D15N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D4N", mUpdatedLagrangian3D4N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D5N", mUpdatedLagrangian3D5N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D6N", mUpdatedLagrangian3D6N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D8N", mUpdatedLagrangian3D8N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D10N", mUpdatedLagrangian3D10N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D13N", mUpdatedLagrangian3D13N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D15N", mUpdatedLagrangian3D15N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D20N", mUpdatedLagrangian3D20N)
    KRATOS_REGISTER_ELEMENT("UpdatedLagrangianElement3D27N", mUpdatedLagrangian3D27N)

    KRATOS_REGISTER_ELEMENT("AxisymUpdatedLagrangianElement2D3N", mAxisymUpdatedLagrangian2D3N)
    KRATOS_REGISTER_ELEMENT("AxisymUpdatedLagrangianElement2D4N", mAxisymUpdatedLagrangian2D4N)
    KRATOS_REGISTER_ELEMENT("AxisymUpdatedLagrangianElement2D6N", mAxisymUpdatedLagrangian2D6N)
    KRATOS_REGISTER_ELEMENT("AxisymUpdatedLagrangianElement2D8N", mAxisymUpdatedLagrangian2D8N)
    KRATOS_REGISTER_ELEMENT("AxisymUpdatedLagrangianElement2D9N", mAxisymUpdatedLagrangian2D9N)

    // Register the bushing element
    KRATOS_REGISTER_ELEMENT("BushingElement3D2N", mBushingElement3D2N);

    // Register the spring damper element
    KRATOS_REGISTER_ELEMENT("SpringDamperElement2D", mSpringDamperElement2D);
    KRATOS_REGISTER_ELEMENT("SpringDamperElement3D", mSpringDamperElement3D);
    KRATOS_REGISTER_ELEMENT("SpringDamperElement3D2N", mSpringDamperElement3D); // DEPRECATED, only here for backward compatibility, should be removed after some time

    //Register the adjoint elements
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferencingShellThinElement3D3N", mAdjointFiniteDifferencingShellThinElement3D3N )
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferenceCrBeamElementLinear3D2N", mAdjointFiniteDifferenceCrBeamElementLinear3D2N )
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferenceTrussElement3D2N", mAdjointFiniteDifferenceTrussElement3D2N)
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferenceTrussLinearElement3D2N", mAdjointFiniteDifferenceTrussLinearElement3D2N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianAdjointElement2D3N", mTotalLagrangianAdjoint2D3N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianAdjointElement2D4N", mTotalLagrangianAdjoint2D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianAdjointElement2D6N", mTotalLagrangianAdjoint2D6N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianAdjointElement3D4N", mTotalLagrangianAdjoint3D4N)
    KRATOS_REGISTER_ELEMENT("TotalLagrangianAdjointElement3D8N", mTotalLagrangianAdjoint3D8N)
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferencingSmallDisplacementElement3D4N", mAdjointFiniteDifferencingSmallDisplacementElement3D4N)
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferencingSmallDisplacementElement3D6N", mAdjointFiniteDifferencingSmallDisplacementElement3D6N)
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferencingSmallDisplacementElement3D8N", mAdjointFiniteDifferencingSmallDisplacementElement3D8N)
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferencingSmallDisplacementElement3D10N", mAdjointFiniteDifferencingSmallDisplacementElement3D10N)
    KRATOS_REGISTER_ELEMENT("AdjointFiniteDifferenceSpringDamperElement3D2N", mAdjointFiniteDifferenceSpringDamperElement3D2N)

    // Register the conditions
    // Point loads
    KRATOS_REGISTER_CONDITION("PointLoadCondition2D1N", mPointLoadCondition2D1N)
    KRATOS_REGISTER_CONDITION("PointLoadCondition3D1N", mPointLoadCondition3D1N)
    KRATOS_REGISTER_CONDITION("PointContactCondition2D1N", mPointContactCondition2D1N)
    KRATOS_REGISTER_CONDITION("RotatingBodyLoadCondition", mRotatingBodyLoadCondition)
    KRATOS_REGISTER_CONDITION("GyroscopicCondition3D1N", mGyroscopicCondition3D1N)
    KRATOS_REGISTER_CONDITION("GyroscopicCondition3D2N", mGyroscopicCondition3D2N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition2D2N", mAbsorbingBoundaryCondition2D2N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition2D3N", mAbsorbingBoundaryCondition2D3N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition3D3N", mAbsorbingBoundaryCondition3D3N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition3D4N", mAbsorbingBoundaryCondition3D4N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition3D6N", mAbsorbingBoundaryCondition3D6N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition3D8N", mAbsorbingBoundaryCondition3D8N)
    KRATOS_REGISTER_CONDITION("AbsorbingBoundaryCondition3D9N", mAbsorbingBoundaryCondition3D9N)
    KRATOS_REGISTER_CONDITION("PointContactCondition3D1N", mPointContactCondition3D1N)
    KRATOS_REGISTER_CONDITION("ImaginaryPointLoadCondition2D1N", mImaginaryPointLoadCondition2D1N)
    KRATOS_REGISTER_CONDITION("ImaginaryPointLoadCondition3D1N", mImaginaryPointLoadCondition3D1N)

    KRATOS_REGISTER_CONDITION("AxisymPointLoadCondition2D1N", mAxisymPointLoadCondition2D1N)

    // Line loads
    KRATOS_REGISTER_CONDITION("LineLoadCondition2D2N", mLineLoadCondition2D2N)
    KRATOS_REGISTER_CONDITION("LineLoadCondition2D3N", mLineLoadCondition2D3N)
    KRATOS_REGISTER_CONDITION("LineLoadCondition2D4N", mLineLoadCondition2D4N)
    KRATOS_REGISTER_CONDITION("LineLoadCondition2D5N", mLineLoadCondition2D5N)
    KRATOS_REGISTER_CONDITION("LineLoadCondition3D2N", mLineLoadCondition3D2N)
    KRATOS_REGISTER_CONDITION("LineLoadCondition3D3N", mLineLoadCondition3D3N)

    KRATOS_REGISTER_CONDITION("SmallDisplacementLineLoadCondition2D2N", mSmallDisplacementLineLoadCondition2D2N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementLineLoadCondition2D3N", mSmallDisplacementLineLoadCondition2D3N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementLineLoadCondition2D4N", mSmallDisplacementLineLoadCondition2D4N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementLineLoadCondition2D5N", mSmallDisplacementLineLoadCondition2D5N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementLineLoadCondition3D2N", mSmallDisplacementLineLoadCondition3D2N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementLineLoadCondition3D3N", mSmallDisplacementLineLoadCondition3D3N)

    KRATOS_REGISTER_CONDITION("AxisymLineLoadCondition2D2N", mAxisymLineLoadCondition2D2N)
    KRATOS_REGISTER_CONDITION("AxisymLineLoadCondition2D3N", mAxisymLineLoadCondition2D3N)

    // Surface loads
    KRATOS_REGISTER_CONDITION("SurfaceLoadCondition3D3N", mSurfaceLoadCondition3D3N)
    KRATOS_REGISTER_CONDITION("SurfaceLoadCondition3D4N", mSurfaceLoadCondition3D4N)
    KRATOS_REGISTER_CONDITION("SurfaceLoadCondition3D6N", mSurfaceLoadCondition3D6N)
    KRATOS_REGISTER_CONDITION("SurfaceLoadCondition3D8N", mSurfaceLoadCondition3D8N)
    KRATOS_REGISTER_CONDITION("SurfaceLoadCondition3D9N", mSurfaceLoadCondition3D9N)

    KRATOS_REGISTER_CONDITION("SmallDisplacementSurfaceLoadCondition3D3N", mSmallDisplacementSurfaceLoadCondition3D3N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementSurfaceLoadCondition3D4N", mSmallDisplacementSurfaceLoadCondition3D4N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementSurfaceLoadCondition3D6N", mSmallDisplacementSurfaceLoadCondition3D6N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementSurfaceLoadCondition3D8N", mSmallDisplacementSurfaceLoadCondition3D8N)
    KRATOS_REGISTER_CONDITION("SmallDisplacementSurfaceLoadCondition3D9N", mSmallDisplacementSurfaceLoadCondition3D9N)

    // Point moment
    KRATOS_REGISTER_CONDITION("PointMomentCondition3D1N", mPointMomentCondition3D1N);

    // Adjoint conditions
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticPointLoadCondition2D1N", mAdjointSemiAnalyticPointLoadCondition2D1N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticPointLoadCondition3D1N", mAdjointSemiAnalyticPointLoadCondition3D1N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticSurfaceLoadCondition3D3N", mAdjointSemiAnalyticSurfaceLoadCondition3D3N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticSurfaceLoadCondition3D4N", mAdjointSemiAnalyticSurfaceLoadCondition3D4N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticSurfaceLoadCondition3D6N", mAdjointSemiAnalyticSurfaceLoadCondition3D6N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D3N", mAdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D3N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D4N", mAdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D4N )
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticLineLoadCondition3D2N", mAdjointSemiAnalyticLineLoadCondition3D2N)
    KRATOS_REGISTER_CONDITION("AdjointSemiAnalyticSmallDisplacementLineLoadCondition3D2N", mAdjointSemiAnalyticSmallDisplacementLineLoadCondition3D2N)

    // Displacement-Control Conditions
    KRATOS_REGISTER_CONDITION("DisplacementControlCondition3D1N", mDisplacementControlCondition3D1N)

    // SBM displacement conditions
    KRATOS_REGISTER_CONDITION("DisplacementShiftedBoundaryCondition", mDisplacementShiftedBoundaryCondition)

    // Moving loads
    KRATOS_REGISTER_CONDITION("MovingLoadCondition2D2N", mMovingLoadCondition2D2N)
    KRATOS_REGISTER_CONDITION("MovingLoadCondition2D3N", mMovingLoadCondition2D3N)
    KRATOS_REGISTER_CONDITION("MovingLoadCondition3D2N", mMovingLoadCondition3D2N)
    KRATOS_REGISTER_CONDITION("MovingLoadCondition3D3N", mMovingLoadCondition3D3N)


    // Register linear elastics laws
    KRATOS_REGISTER_CONSTITUTIVE_LAW("TrussConstitutiveLaw", mTrussConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("BeamConstitutiveLaw", mBeamConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearElastic3DLaw", mElasticIsotropic3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("FlexibleLinearElastic3DLaw", mFlexibleElasticIsotropic3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearElasticPlaneStrain2DLaw", mLinearPlaneStrain);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearElasticPlaneStress2DLaw", mLinearPlaneStress);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearElasticAxisym2DLaw", mAxisymElasticIsotropic);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UserProvidedLinearElastic2DLaw", mUserProvidedLinearElastic2DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("UserProvidedLinearElastic3DLaw", mUserProvidedLinearElastic3DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HomogenizedElastic2DLaw", mHomogenizedElastic2DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HomogenizedElastic3DLaw", mHomogenizedElastic3DLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("HomogenizedElasticShellLaw", mHomogenizedElasticShellLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("TimoshenkoBeamElasticConstitutiveLaw", mTimoshenkoBeamElasticConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("TimoshenkoBeamPlaneStrainElasticConstitutiveLaw", mTimoshenkoBeamPlaneStrainElasticConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("TimoshenkoBeamElasticConstitutiveLaw3D", mTimoshenkoBeamElasticConstitutiveLaw3D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("FiberSectionConstitutiveLaw", mFiberSectionConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("FiberSectionConstitutiveLaw2D", mFiberSectionConstitutiveLaw2D);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("FiberSectionWithWarpingConstitutiveLaw", mFiberSectionWithWarpingConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("WarpingBeamElasticConstitutiveLaw", mWarpingBeamElasticConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ReissnerMindlinShellElasticConstitutiveLaw", mReissnerMindlinShellElasticConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("ThermalTrussConstitutiveLaw", mThermalTrussConstitutiveLaw);
    KRATOS_REGISTER_CONSTITUTIVE_LAW("LinearNodalSpringConstitutiveLaw", mLinearNodalSpringConstitutiveLaw);

}
}  // namespace Kratos.
