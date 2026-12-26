// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos StructuralMechanicsApplication Team
//

#pragma once

// System includes

// External includes

// Project includes
#include "custom_constitutive/beam_constitutive_law.h"
#include "custom_utilities/beam_cross_section.h"

namespace Kratos
{

/**
 * @class Integrated3DBeamConstitutiveLaw
 * @ingroup StructuralMechanicsApplication
 * @brief Beam constitutive law that delegates cross-section integration of 3D constitutive laws
 *        to an internal BeamCrossSection instance.
 * @details Input strain vector has size 6: [eps_x, kappa_x, kappa_y, kappa_z, gamma_xy, gamma_xz].
 *          Output stress vector has size 6: [N, Mx, My, Mz, Vy, Vz], with a full coupled 6x6 tangent matrix.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) Integrated3DBeamConstitutiveLaw
    : public BeamConstitutiveLaw
{
public:
    ///@name Type Definitions
    ///@{

    using BaseType = BeamConstitutiveLaw;
    using SizeType = std::size_t;

    KRATOS_CLASS_POINTER_DEFINITION(Integrated3DBeamConstitutiveLaw);

    ///@}
    ///@name Life Cycle
    ///@{

    Integrated3DBeamConstitutiveLaw();

    Integrated3DBeamConstitutiveLaw(const Integrated3DBeamConstitutiveLaw& rOther);

    ~Integrated3DBeamConstitutiveLaw() override = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ///@}
    ///@name Operations
    ///@{

    void GetLawFeatures(Features& rFeatures) override;

    SizeType GetStrainSize() const override
    {
        return 6;
    }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues
    ) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues
    ) override;

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool RequiresInitializeMaterialResponse() override;
    bool RequiresFinalizeMaterialResponse() override;

    void InitializeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void InitializeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void InitializeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo
    ) const override;

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Matrix>& rThisVariable) override;

    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override;
    Matrix& GetValue(const Variable<Matrix>& rThisVariable, Matrix& rValue) override;

    ///@}
    ///@name Access
    ///@{

    const BeamCrossSection::Pointer& pGetCrossSection() const
    {
        return mpCrossSection;
    }

    BeamCrossSection::Pointer pGetCrossSection()
    {
        return mpCrossSection;
    }

    ///@}

protected:
    ///@name Protected Member Variables
    ///@{

    BeamCrossSection::Pointer mpCrossSection = nullptr;

    ///@}
    ///@name Protected Operations
    ///@{

    virtual bool Is2D() const
    {
        return false;
    }

    ///@}

private:
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
        rSerializer.save("CrossSection", mpCrossSection);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType);
        rSerializer.load("CrossSection", mpCrossSection);
    }

    ///@}
};

/**
 * @class Integrated2DBeamConstitutiveLaw
 * @ingroup StructuralMechanicsApplication
 * @brief 2D Timoshenko beam constitutive law backed by BeamCrossSection (integrating 3D constitutive laws).
 * @details Input strain vector has size 3: [eps_x, kappa_z, gamma_xy].
 *          Output stress vector has size 3: [N, Mz, Vy], with a full coupled 3x3 tangent matrix.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) Integrated2DBeamConstitutiveLaw
    : public Integrated3DBeamConstitutiveLaw
{
public:
    ///@name Type Definitions
    ///@{

    using BaseType = Integrated3DBeamConstitutiveLaw;
    using SizeType = std::size_t;

    KRATOS_CLASS_POINTER_DEFINITION(Integrated2DBeamConstitutiveLaw);

    ///@}
    ///@name Life Cycle
    ///@{

    Integrated2DBeamConstitutiveLaw() = default;

    Integrated2DBeamConstitutiveLaw(const Integrated2DBeamConstitutiveLaw& rOther)
        : BaseType(rOther)
    {}

    ~Integrated2DBeamConstitutiveLaw() override = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ///@}
    ///@name Operations
    ///@{

    void GetLawFeatures(Features& rFeatures) override;

    SizeType GetStrainSize() const override
    {
        return 3;
    }

    ///@}

protected:
    bool Is2D() const override
    {
        return true;
    }

private:
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType);
    }

    ///@}
};

} // namespace Kratos
