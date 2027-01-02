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
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class FiberSection
 * @ingroup StructuralMechanicsApplication
 * @brief Positions, areas and materials of the fibres of a beam section. It does not change, so all the points with the same section share it
 * @details The settings have
 * - "patches": with "properties_id" and "divisions", and "type"
 *      "rectangle": "y" and "z", with the two limits
 *      "quadrilateral": "points", with the four corners [y, z] in order
 *      "circle": "center", "radius" and "inner_radius". The divisions are the ones of the radius and of the angle
 * - "bars": each one with "properties_id" and "diameter" or "area", and with its position "y" and "z", or with "start", "end" and "number" for a row of equal bars. With "displaced_properties_id"
 *   the area of the bar is taken from that material
 * - "fibers": rows [y, z, area, properties id], like the ones of SectionPropertiesUtility::GetFibers. A fifth value is the warping function from the shear centre, for the laws of beams with warping
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) FiberSection
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(FiberSection);

    struct Fiber
    {
        double Y = 0.0;
        double Z = 0.0;
        double Area = 0.0;
        std::size_t Material = 0; /// Position in the list of the identifiers of the properties
        double Warping = 0.0;     /// Axial displacement for an unit rate of twist
    };

    FiberSection() = default;

    explicit FiberSection(Kratos::Parameters Settings);

    const std::vector<Fiber>& GetFibers() const { return mFibers; }

    /// Identifiers of the sub properties
    const std::vector<std::size_t>& GetMaterials() const { return mMaterials; }

    double GetArea() const;

private:
    std::vector<Fiber> mFibers;
    std::vector<std::size_t> mMaterials;

    void Add(const double Y, const double Z, const double Area, const int PropertiesId, const double Warping = 0.0);

    void AddPatch(Kratos::Parameters Settings);

    void AddBars(Kratos::Parameters Settings);

    friend class Serializer;

    void save(Serializer& rSerializer) const;

    void load(Serializer& rSerializer);
};

/**
 * @class FiberSectionConstitutiveLaw
 * @ingroup StructuralMechanicsApplication
 * @brief Law of a beam section divided in fibres, each one with its own law with one component
 * @details The strain of a fibre in (y, z), the coordinates in the second and the third local axes, is
 *      e = axial strain + z curvature_y - y curvature_z
 * where the curvatures are the derivatives of the rotations around the local axes (right hand rule). The fibres give the axial force and the bending moments with the full coupled tangent:
 *      N = sum(s A),  My = sum(s z A),  Mz = -sum(s y A)
 * The shear forces and the torsion are elastic and not coupled, with the shear modulus of the properties of the beam.
 *
 * The laws of the fibres are in the sub properties of the properties of the beam. They can be any law with strain size 1. With FIBER_TEMPERATURE, the increments of temperature of the fibres, and
 * THERMAL_EXPANSION_COEFFICIENT in the sub properties there are thermal strains.
 *
 * See E. Spacone, F. C. Filippou, F. F. Taucer, Fibre beam-column model for non-linear analysis of R/C frames, Earthquake Eng. Struct. Dyn. 25 (1996) 711-742
 *
 * With warping there are two more strains: the derivative b of the rate of twist, and half of its square, t. They add w b + (y^2 + z^2) t to the strain of the fibres, where w is its warping. The second term is
 * the helix of the fibres in a large twist, the one of Wagner. Their stresses are the bimoment, sum(s w A), and sum(s (y^2 + z^2) A).
 *
 * @tparam TStrainSize 6 in 3D (axial, torsion, curvature y, curvature z, shear y, shear z), 8 in 3D with warping (the same ones and the last two), or 3 in 2D (axial, curvature, shear), where only the coordinate y is used
 */
template<std::size_t TStrainSize>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) FiberSectionConstitutiveLaw
    : public ConstitutiveLaw
{
public:
    using BaseType = ConstitutiveLaw;

    KRATOS_CLASS_POINTER_DEFINITION(FiberSectionConstitutiveLaw);

    FiberSectionConstitutiveLaw() = default;

    /// The laws of the fibres are also copied
    FiberSectionConstitutiveLaw(const FiberSectionConstitutiveLaw& rOther);

    ConstitutiveLaw::Pointer Clone() const override;

    /// With "section", see FiberSection, and "shear", with "area_y", "area_z" and "torsion_constant". If they are zero, they are the ones of the properties
    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    SizeType WorkingSpaceDimension() override { return TStrainSize == 3 ? 2 : 3; }

    SizeType GetStrainSize() const override { return TStrainSize; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }

    void GetLawFeatures(Features& rFeatures) override;

    bool RequiresInitializeMaterialResponse() override { return false; }

    bool RequiresFinalizeMaterialResponse() override { return true; }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    /// RIGHT_HANDED_CURVATURES, because in some elements the curvature y has the opposite sign
    bool Has(const Variable<bool>& rThisVariable) override;

    /// FIBER_STRESS and FIBER_STRAIN at the end of the last step, and FIBER_TEMPERATURE
    bool Has(const Variable<Vector>& rThisVariable) override;
    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    /// FIBER_GEOMETRY, with the rows [y, z, area, properties id]
    bool Has(const Variable<Matrix>& rThisVariable) override;
    Matrix& GetValue(const Variable<Matrix>& rThisVariable, Matrix& rValue) override;

    /// FIBER_TEMPERATURE
    void SetValue(
        const Variable<Vector>& rThisVariable,
        const Vector& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    /// Axial force and bending moments, and with warping the two stresses of the twist
    static constexpr std::size_t NumberOfFiberStrains = TStrainSize == 8 ? 5 : (TStrainSize == 6 ? 3 : 2);

    /// Derivatives of the strain of a fibre
    using DerivativesType = std::array<double, 5>;

    FiberSection::Pointer mpSection;
    std::array<double, 3> mElasticConstants{}; /// Shear areas and torsion constant, or zero to use the ones of the properties
    std::vector<ConstitutiveLaw::Pointer> mFiberLaws;
    Vector mFiberStrains, mFiberStresses, mFiberTemperatures;

    /// The elastic stiffness of the components without fibres
    std::array<double, 3> CalculateElasticStiffness(const Properties& rMaterialProperties) const;

    /// Calls rOperation(fibre, properties, derivatives of the strain, values) for each fibre
    template<class TOperation>
    void ForEachFiber(
        ConstitutiveLaw::Parameters& rValues,
        const Vector& rStrainVector,
        TOperation&& rOperation) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class FiberSectionConstitutiveLaw

} // namespace Kratos
