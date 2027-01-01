// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

#include "custom_constitutive/constitutive_law_dimension.h"
#include "custom_retention/retention_law.h"
#include "includes/constitutive_law.h"

namespace Kratos
{

/// Uses a three-dimensional small strain law of another application, such as the ones of
/// ConstitutiveLawsApplication, in the elements of this application:
///
///     "constitutive_law" : {"name" : "GeoSolidLawAdapterPlaneStrain2D", "base_law" : "SmallStrainImplicitModifiedCamClay3DLaw"}
///
/// The effective stress that the element has when its laws are initialized, for instance the one of the
/// K0 procedure, is the initial stress of the base law. If the law has an initial state, it uses that one.
///
/// With "uses_suction" : true the base law works with the net stress and the suction, as the Barcelona
/// model. The suction is the positive part of the pore pressure. It is given to the base law as the
/// variable SUCTION, and its value before the first step as INITIAL_SUCTION. The net stress is the total
/// one without suction, and with it the effective stress of the element plus the part of the suction,
/// so the equilibrium has the net stress for any retention law. The tangent does not have the derivatives
/// with respect to the suction. It needs BIOT_COEFFICIENT.
class KRATOS_API(GEO_MECHANICS_APPLICATION) GeoSolidLawAdapter : public ConstitutiveLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(GeoSolidLawAdapter);

    GeoSolidLawAdapter() = default;
    explicit GeoSolidLawAdapter(std::unique_ptr<ConstitutiveLawDimension> pConstitutiveDimension);
    GeoSolidLawAdapter(const GeoSolidLawAdapter& rOther);
    GeoSolidLawAdapter& operator=(const GeoSolidLawAdapter&) = delete;
    GeoSolidLawAdapter(GeoSolidLawAdapter&&)                 = delete;
    GeoSolidLawAdapter& operator=(GeoSolidLawAdapter&&)      = delete;
    ~GeoSolidLawAdapter() override                           = default;

    [[nodiscard]] ConstitutiveLaw::Pointer Clone() const override;
    [[nodiscard]] ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;
    [[nodiscard]] ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters,
                                                  const Properties&  rProperties) const override;

    void                   GetLawFeatures(Features& rFeatures) override;
    SizeType               WorkingSpaceDimension() override;
    [[nodiscard]] SizeType GetStrainSize() const override;
    bool                   IsIncremental() override;
    StrainMeasure          GetStrainMeasure() override;
    StressMeasure          GetStressMeasure() override;
    bool                   RequiresInitializeMaterialResponse() override;
    bool                   RequiresFinalizeMaterialResponse() override;

    void InitializeMaterial(const Properties&   rMaterialProperties,
                            const GeometryType& rElementGeometry,
                            const Vector&       rShapeFunctionsValues) override;
    void ResetMaterial(const Properties&   rMaterialProperties,
                       const GeometryType& rElementGeometry,
                       const Vector&       rShapeFunctionsValues) override;
    void InitializeMaterialResponseCauchy(Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(Parameters& rValues) override;
    void FinalizeMaterialResponseCauchy(Parameters& rValues) override;

    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::Has;
    using ConstitutiveLaw::SetValue;
    bool    Has(const Variable<double>& rVariable) override;
    bool    Has(const Variable<Vector>& rVariable) override;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;
    void    SetValue(const Variable<double>& rVariable, const double& rValue, const ProcessInfo& rProcessInfo) override;
    void    SetValue(const Variable<Vector>& rVariable, const Vector& rValue, const ProcessInfo& rProcessInfo) override;

    [[nodiscard]] int Check(const Properties&   rMaterialProperties,
                            const GeometryType& rElementGeometry,
                            const ProcessInfo&  rCurrentProcessInfo) const override;

    [[nodiscard]] std::string Info() const override;

private:
    std::unique_ptr<ConstitutiveLawDimension> mpConstitutiveDimension;
    ConstitutiveLaw::Pointer                  mpBaseLaw;
    RetentionLaw::Pointer                     mpRetentionLaw;
    bool                                      mUsesSuction = false;
    Vector                                    mInitialStress; // Effective stress of the element
    bool                                      mIsModelInitialized = false;
    bool                                      mIsBaseLawPrepared  = false;

    void CheckBaseLaw() const;
    void PrepareBaseLaw(Parameters& rValues);

    /// Part of the suction in the stress of the element: chi alpha s
    [[nodiscard]] double CalculateSuctionStress(const Properties& rProperties, double Suction) const;

    /// Calls the function with the parameters for the base law, with six components
    template <typename FunctionType>
    void ExecuteIn3D(Parameters& rValues, const FunctionType& rFunction);

    friend class Serializer;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
