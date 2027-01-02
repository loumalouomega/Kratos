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

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class WarpingBeamElasticConstitutiveLaw
 * @ingroup StructuralMechanicsApplication
 * @brief Elastic section of the beams with warping
 * @details The strains are (axial, torsion, curvature y, curvature z, shear y, shear z, warping, helix), see FiberSectionConstitutiveLaw: the warping is the second derivative of the twist, and the helix half of the square of
 * the first one. The local axes must be the principal ones, with the origin in the centroid.
 *
 * The properties are YOUNG_MODULUS, POISSON_RATIO, CROSS_AREA, I22, I33, IT and WARPING_CONSTANT, and optionally AREA_EFFECTIVE_Y and AREA_EFFECTIVE_Z, and WAGNER_COEFFICIENT_Y, WAGNER_COEFFICIENT_Z, SHEAR_CENTER_Y and
 * SHEAR_CENTER_Z for the sections that are not symmetric. SectionPropertiesSolver.AssignWarpingToProperties calculates all of them. They give the integrals of y^2 + z^2 by 1, y and z, which couple the helix with the axial
 * force and the moments. The stiffness of the helix with itself is the smallest one that is compatible with them, so the increase of stiffness of narrow sections with a very large twist is not complete: for that, use fibres.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) WarpingBeamElasticConstitutiveLaw
    : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(WarpingBeamElasticConstitutiveLaw);

    ConstitutiveLaw::Pointer Clone() const override { return Kratos::make_shared<WarpingBeamElasticConstitutiveLaw>(*this); }

    SizeType WorkingSpaceDimension() override { return 3; }

    SizeType GetStrainSize() const override { return 8; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }

    void GetLawFeatures(Features& rFeatures) override;

    bool RequiresInitializeMaterialResponse() override { return false; }

    bool RequiresFinalizeMaterialResponse() override { return false; }

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    }

}; // Class WarpingBeamElasticConstitutiveLaw

} // namespace Kratos
