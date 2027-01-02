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

// System includes
#include <string>
#include <vector>

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{

/**
 * @class ReinforcementGridLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Reinforcement mats: layers of parallel bars that only have force in their direction, with any uniaxial law
 * @details With TStrainSize = 3 it is the law of a membrane with the bars ("ReinforcementMembraneLaw"), whose nodes can be shared with the faces of solids or tied to them (EmbeddedEntityUtility). With 8 it is a section of thick shell
 * ("ReinforcedShellSectionLaw"): the mats, with offsets, added to another law of the section, such as the ones that integrate the concrete in the thickness. For each mat, with the direction d in the local axes of the element:
 *
 *     e = d . (E + h K) . d,     N = A sigma(e) d (x) d,     M = h N
 *
 * The bars do not have shear or bending stiffness by themselves. The settings are
 *
 *     "base_law" : law of the rest of the section, only in the shells. Optional
 *     "grids"    : list of mats:
 *         "base_law"       : uniaxial law, name or settings. By default "TrussConstitutiveLaw"
 *         "properties_id"  : sub properties with its material. By default 0, the properties of the element
 *         "area"           : area of steel by unit of width
 *         "angle"          : of the bars with the first local axis, in degrees
 *         "offset"         : h, from the middle surface, in the direction of the normal
 *         "corrosion"      : part of the area that is lost, c. If it is not given, it is REINFORCEMENT_CORROSION of the material of the mat (which can have an accessor), or zero
 *         "strength_loss"  : a_s. The strength of the rest of the steel has the factor 1 - a_s c
 *         "ductility_loss" : a_d. The ultimate strain has the factor 1 - a_d c
 *         "ultimate_strain": tensile strain where the bars begin to break. The stress falls linearly to zero in a 10 % more of strain, and it does not come back. By default 0, without rupture
 *
 * Linear losses of strength and ductility are the form fitted to tests by Y.G. Du, L.A. Clark and A.H.C. Chan, Residual capacity of corroded reinforcing bars, Magazine of Concrete Research 57, 2005. The coefficients are data of the user.
 *
 * The properties need THICKNESS, which multiplies the stresses of the membranes: they are N / THICKNESS. REINFORCEMENT_STRESSES and REINFORCEMENT_STRAINS have one value for each mat. The other results are the ones of the base law.
 */
template<std::size_t TStrainSize>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) ReinforcementGridLaw
    : public ConstitutiveLaw
{
public:
    static_assert(TStrainSize == 3 || TStrainSize == 8, "Membranes or thick shells");

    using BaseType = ConstitutiveLaw;
    using BaseType::GetValue;
    using BaseType::SetValue;
    using BaseType::Has;
    using BaseType::CalculateValue;

    KRATOS_CLASS_POINTER_DEFINITION(ReinforcementGridLaw);

    ReinforcementGridLaw() = default;

    ReinforcementGridLaw(const ReinforcementGridLaw& rOther);

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    SizeType WorkingSpaceDimension() override { return TStrainSize == 3 ? 2 : 3; }

    SizeType GetStrainSize() const override { return TStrainSize; }

    void GetLawFeatures(Features& rFeatures) override;

    bool RequiresInitializeMaterialResponse() override;

    bool RequiresFinalizeMaterialResponse() override { return true; }

    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void InitializeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { InitializeMaterialResponseCauchy(rValues); }
    void InitializeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { CalculateMaterialResponseCauchy(rValues); }
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override { FinalizeMaterialResponseCauchy(rValues); }
    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool Has(const Variable<double>& rThisVariable) override;
    bool Has(const Variable<Vector>& rThisVariable) override;

    double& GetValue(
        const Variable<double>& rThisVariable,
        double& rValue) override;

    Vector& GetValue(
        const Variable<Vector>& rThisVariable,
        Vector& rValue) override;

    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rThisVariable,
        double& rValue) override;

    Vector& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<Vector>& rThisVariable,
        Vector& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

private:
    struct Grid
    {
        ConstitutiveLaw::Pointer pLaw;
        int PropertiesId = 0;
        double Area = 0.0;
        double Angle = 0.0;             /// Degrees
        double Offset = 0.0;
        double Corrosion = -1.0;        /// Negative if it is the one of the material
        double StrengthLoss = 0.0;
        double DuctilityLoss = 0.0;
        double UltimateStrain = 0.0;

        // State
        double MaximumStrain = 0.0;     /// Divided by the ultimate strain of the moment
        double Strain = 0.0, Stress = 0.0;  /// Of the last finished step

        friend class Serializer;
        void save(Serializer& rSerializer) const;
        void load(Serializer& rSerializer);
    };

    /// Values of one mat
    struct Response
    {
        double Strain = 0.0;
        double Stress = 0.0;            /// By unit of the area without corrosion
        double Tangent = 0.0;
        double MaximumStrain = 0.0;
        array_1d<double, TStrainSize> Projection;    /// e = Projection . E
    };

    ConstitutiveLaw::Pointer mpBaseLaw = nullptr;
    std::vector<Grid> mGrids;

    static const Properties& GetProperties(
        const Grid& rGrid,
        const Properties& rMaterialProperties);

    /// Calls a function of the uniaxial law with its strain and its material
    Response CalculateGrid(
        Grid& rGrid,
        ConstitutiveLaw::Parameters& rValues,
        const bool CalculateTangent,
        const bool Finalize) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
