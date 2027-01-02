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
#include <array>
#include <vector>

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class SectionPropertiesUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Constants of a beam section of any shape, from a mesh of it
 * @details The coordinates X and Y of the nodes are y and z, the second and the third local axes of the beam. The elements can be any surface.
 *
 * With several materials, each area is multiplied by the quotient between its elastic modulus (axial force, bending and warping) or its shear modulus (torsion and shear) and the one of reference.
 *
 * The torsion uses the warping function w, where the stress is G (grad w + (-z, y)) for an unit twist. The constants are the ones of Saint-Venant torsion, the shear centre of Trefftz and the warping
 * constant of Vlasov. The stress of the shear forces is G grad(f), in equilibrium with the variation of the bending stress, without the effect of the Poisson ratio. The shear areas have the same
 * energy: 5/6 of the area in a rectangle.
 *
 * See W. D. Pilkey, Analysis and Design of Elastic Beams, Wiley, 2002
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) SectionPropertiesUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(SectionPropertiesUtility);

    struct Results
    {
        double Area = 0.0;      /// With the quotients of the elastic moduli, like all the next ones
        double ShearAreaSum = 0.0; /// Area with the quotients of the shear moduli
        double Mass = 0.0;      /// Per unit of length, if the materials have DENSITY
        array_1d<double, 2> Centroid = ZeroVector(2);
        double Iyy = 0.0;       /// Integral of z^2, from the centroid: I22 of the beams
        double Izz = 0.0;       /// Integral of y^2, from the centroid: I33 of the beams
        double Iyz = 0.0;       /// Integral of y z, from the centroid
        double PrincipalAngle = 0.0; /// From the axis y to the axis with the largest inertia of bending, in radians
        double LargestInertia = 0.0;
        double SmallestInertia = 0.0;
        double TorsionConstant = 0.0;
        array_1d<double, 2> ShearCenter = ZeroVector(2);
        double WarpingConstant = 0.0;
        double WagnerCoefficientY = 0.0; /// Integral of z (y^2 + z^2) from the centroid, divided by Iyy, minus twice the coordinate z of the shear centre from the centroid
        double WagnerCoefficientZ = 0.0; /// Integral of y (y^2 + z^2) from the centroid, divided by Izz, minus twice the coordinate y of the shear centre from the centroid
        double ShearAreaY = 0.0; /// AREA_EFFECTIVE_Y of the beams
        double ShearAreaZ = 0.0; /// AREA_EFFECTIVE_Z of the beams
        double ShearCoupling = 0.0; /// Inverse of the area that couples both shear forces, 0 with an axis of symmetry
    };

    /// With reference moduli equal to zero, all the materials are the same
    SectionPropertiesUtility(
        ModelPart& rModelPart,
        const double ReferenceYoungModulus = 0.0,
        const double ReferencePoissonRatio = 0.0);

    const Results& GetResults() const { return mResults; }

    /// Fibres for FiberSection: rows [y, z, area, properties id], with the coordinates from the centroid. Each element has Order points of Gauss in each direction, and the area is the real one. With WithWarping
    /// there is a fifth value, the warping function
    Matrix GetFibers(const int Order = 1, const bool WithWarping = false) const;

    /// Warping function from the shear centre, for each node in the order of the model part
    const Vector& GetWarpingFunction() const { return mWarping; }

    /// Values of a nodal variable in the points of a section, like its temperature in the fibres. The first two columns of rPoints are X and Y
    static Vector InterpolateVariable(
        const ModelPart& rModelPart,
        const Variable<double>& rVariable,
        const Matrix& rPoints);

private:
    struct Point
    {
        double Y, Z, Weight, ElasticFactor, ShearFactor, Density;
        Vector N;
        Matrix DN;
        std::vector<std::size_t> Indices;
        std::size_t PropertiesId;
    };

    ModelPart& mrModelPart;
    double mReferenceYoungModulus, mReferencePoissonRatio;
    Results mResults;
    Vector mWarping;

    std::vector<Point> CalculatePoints() const;

    void Calculate();
};

} // namespace Kratos
