// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once
#pragma once

// System includes
#include <array>

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class Wrapper3DLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Base class of the laws that use a three-dimensional law inside
 * @details It owns the law and passes to it the material data, the history and the output. The derived classes compute the
 * strain that the law receives and the stress and the tangent that the element needs.
 *
 * The law is chosen in the material file, by its name or with its own settings:
 *
 *     "constitutive_law" : {"name" : "...", "base_law" : "LinearElastic3DLaw"}
 *
 * The properties of the material are the ones of the law.
 * @tparam TVoigtSize The size of the strain vector of the element: 6 (3D), 4 (axisymmetric), 3 (plane strain and plane stress) or 1 (uniaxial)
 */
template<std::size_t TVoigtSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) Wrapper3DLaw
    : public ConstitutiveLaw
{
public:
    static_assert(TVoigtSize == 1 || TVoigtSize == 3 || TVoigtSize == 4 || TVoigtSize == 6, "Only uniaxial, plane, axisymmetric and 3D laws");

    using BaseType = ConstitutiveLaw;

    KRATOS_CLASS_POINTER_DEFINITION(Wrapper3DLaw);

    Wrapper3DLaw() = default;

    explicit Wrapper3DLaw(ConstitutiveLaw::Pointer pBaseLaw) : mpBaseLaw(pBaseLaw) {}

    Wrapper3DLaw(const Wrapper3DLaw& rOther)
        : BaseType(rOther)
        , mpBaseLaw(rOther.mpBaseLaw ? rOther.mpBaseLaw->Clone() : nullptr)
    {}

    /// The law used inside
    ConstitutiveLaw::Pointer pGetBaseLaw() const { return mpBaseLaw; }

    SizeType WorkingSpaceDimension() override { return TVoigtSize == 6 || TVoigtSize == 1 ? 3 : 2; }

    SizeType GetStrainSize() const override { return TVoigtSize; }

    bool IsIncremental() override { return BaseLaw().IsIncremental(); }

    bool Has(const Variable<bool>& rVariable) override { return BaseLaw().Has(rVariable); }
    bool Has(const Variable<int>& rVariable) override { return BaseLaw().Has(rVariable); }
    bool Has(const Variable<double>& rVariable) override { return BaseLaw().Has(rVariable); }
    bool Has(const Variable<Vector>& rVariable) override { return BaseLaw().Has(rVariable); }
    bool Has(const Variable<Matrix>& rVariable) override { return BaseLaw().Has(rVariable); }
    bool Has(const Variable<array_1d<double, 3>>& rVariable) override { return BaseLaw().Has(rVariable); }
    bool Has(const Variable<array_1d<double, 6>>& rVariable) override { return BaseLaw().Has(rVariable); }

    bool& GetValue(const Variable<bool>& rVariable, bool& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }
    int& GetValue(const Variable<int>& rVariable, int& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }
    double& GetValue(const Variable<double>& rVariable, double& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }
    Matrix& GetValue(const Variable<Matrix>& rVariable, Matrix& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }
    array_1d<double, 3>& GetValue(const Variable<array_1d<double, 3>>& rVariable, array_1d<double, 3>& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }
    array_1d<double, 6>& GetValue(const Variable<array_1d<double, 6>>& rVariable, array_1d<double, 6>& rValue) override { return BaseLaw().GetValue(rVariable, rValue); }

    void SetValue(const Variable<bool>& rVariable, const bool& rValue, const ProcessInfo& rInfo) override { BaseLaw().SetValue(rVariable, rValue, rInfo); }
    void SetValue(const Variable<int>& rVariable, const int& rValue, const ProcessInfo& rInfo) override { BaseLaw().SetValue(rVariable, rValue, rInfo); }
    void SetValue(const Variable<double>& rVariable, const double& rValue, const ProcessInfo& rInfo) override { BaseLaw().SetValue(rVariable, rValue, rInfo); }
    void SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rInfo) override { BaseLaw().SetValue(rVariable, rValue, rInfo); }
    void SetValue(const Variable<Matrix>& rVariable, const Matrix& rValue, const ProcessInfo& rInfo) override { BaseLaw().SetValue(rVariable, rValue, rInfo); }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override
    {
        BaseLaw().InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    }

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override
    {
        BaseLaw().ResetMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    }

    bool RequiresInitializeMaterialResponse() override { return BaseLaw().RequiresInitializeMaterialResponse(); }

    bool RequiresFinalizeMaterialResponse() override { return BaseLaw().RequiresFinalizeMaterialResponse(); }

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    /// Creates the law of "base_law", which is a name or an object with the name and the settings of the law
    static ConstitutiveLaw::Pointer CreateLawFromSettings(
        Kratos::Parameters Settings,
        const Properties& rProperties,
        const SizeType StrainSize);

protected:
    /// The data that the 3D law receives by reference
    struct Data3D
    {
        Matrix DeformationGradient;
        double DeterminantF = 1.0;
        Vector Strain;
        Vector Stress;
        Matrix Tangent;
    };

    /// Position of a component of the element in the vectors of the 3D law
    static constexpr std::size_t GetIndex3D(const std::size_t Index)
    {
        return (TVoigtSize == 3 && Index == 2) ? 3 : Index;
    }

    ConstitutiveLaw& BaseLaw() const
    {
        KRATOS_DEBUG_ERROR_IF_NOT(mpBaseLaw) << "The law does not have a base law." << std::endl;
        return *mpBaseLaw;
    }

    /// Creates the law used inside from the settings of the material file. If there is not any, it is the one that this law already has
    ConstitutiveLaw::Pointer CreateBaseLaw(
        Kratos::Parameters Settings,
        const Properties& rProperties,
        const SizeType StrainSize = 6) const;

    /// Parameters for the 3D law, with the deformation gradient completed with the out of plane direction. The strain is not computed
    ConstitutiveLaw::Parameters CreateParameters3D(
        ConstitutiveLaw::Parameters& rValues,
        Data3D& rData) const;

    /// Number of strain components of the base law
    virtual SizeType GetBaseStrainSize() const { return 6; }

    /// Passes the initial state to the base law
    void UpdateInitialState();

    /// Copies the components of the element
    static void ReduceVector(const Vector& rVector3D, Vector& rVector);

    static void ReduceMatrix(const Matrix& rMatrix3D, Matrix& rMatrix);

    ConstitutiveLaw::Pointer mpBaseLaw = nullptr;

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
