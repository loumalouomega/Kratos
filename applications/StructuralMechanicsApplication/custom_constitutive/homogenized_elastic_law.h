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


// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class HomogenizedElasticLaw
 * @ingroup StructuralMechanicsApplication
 * @brief Linear elastic law with any stiffness matrix, free strains of the temperature, and tables of them. It is the law of the materials of PeriodicCellHomogenizationUtility
 * @details TStrainSize is 3 (2D), 6 (3D) or 8 (thick shells: XX, YY, XY, KXX, KYY, KXY, YZ, XZ). The properties are:
 *
 *   - ELASTICITY_TENSOR: the stiffness. With HOMOGENIZATION_TEMPERATURES it has the matrices of all the temperatures, one below the other.
 *   - THERMAL_EXPANSION_VECTORS (optional): a row with the free strain by degree, or one row for each temperature. The free strain is the one of the current temperature multiplied by TEMPERATURE - REFERENCE_TEMPERATURE.
 *   - HOMOGENIZATION_TEMPERATURES (optional): the temperatures of the tables, in increasing order. The values are constant out of them.
 *   - THICKNESS, in the shells: with it, the stiffness of the transverse shear has the factor t^2 / (t^2 + 0.1 h^2), where h is the largest edge of the element, like in ReissnerMindlinShellElasticConstitutiveLaw.
 */
template<std::size_t TStrainSize>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) HomogenizedElasticLaw
    : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(HomogenizedElasticLaw);

    using BaseType = ConstitutiveLaw;

    HomogenizedElasticLaw() = default;

    ConstitutiveLaw::Pointer Clone() const override { return Kratos::make_shared<HomogenizedElasticLaw>(*this); }

    SizeType WorkingSpaceDimension() override { return TStrainSize == 3 ? 2 : 3; }

    SizeType GetStrainSize() const override { return TStrainSize; }

    StrainMeasure GetStrainMeasure() override { return StrainMeasure_Infinitesimal; }

    StressMeasure GetStressMeasure() override { return StressMeasure_Cauchy; }

    void GetLawFeatures(Features& rFeatures) override;

    bool RequiresInitializeMaterialResponse() override { return false; }

    bool RequiresFinalizeMaterialResponse() override { return false; }

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }

    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }

    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override {}

    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override {}

    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override {}

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override {}

    /// STRAIN_ENERGY
    double& CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<double>& rVariable, double& rValue) override;

    /// The vectors of stresses and strains
    Vector& CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<Vector>& rVariable, Vector& rValue) override;

    /// The stiffness, and the forces and moments of the shells
    Matrix& CalculateValue(ConstitutiveLaw::Parameters& rValues, const Variable<Matrix>& rVariable, Matrix& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    /// Stiffness and free strain with the current temperature
    void CalculateProperties(
        ConstitutiveLaw::Parameters& rValues,
        Matrix& rStiffness,
        Vector& rFreeStrain) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override { KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw) }

    void load(Serializer& rSerializer) override { KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw) }
};

} // namespace Kratos
