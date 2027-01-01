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

#ifdef KRATOS_USE_MGIS

// Application includes
#include "custom_constitutive/user_materials/user_material_law.h"

namespace Kratos
{

/**
 * @class MGISConstitutiveLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law written with MFront and compiled with its generic interface
 * @details The library is loaded with MFrontGenericInterfaceSupport (MGIS). See T. Helfer et al., The MFrontGenericInterfaceSupport
 * project, J. Open Source Softw. 5(48), 2020, and T. Helfer et al., Introducing the open-source MFront code generator, Comput.
 * Math. Appl. 70, 2015.
 *
 * The behaviours can be of small or finite strain, the ones with other gradients or for cohesive zones are not accepted. MFront
 * orders the components xx, yy, zz, xy, xz, yz and multiplies the shear components of the tensors by sqrt(2), and here they are
 * changed to the ones of Kratos. In finite strain the behaviour gives the second Piola-Kirchhoff stress and its derivative with
 * respect to the Green-Lagrange strain.
 *
 * The settings of the law are:
 * @code
 * "constitutive_law" : {
 *     "name"                     : "MGIS3DLaw",
 *     "library"                  : "path/libBehaviour.so",
 *     "behaviour"                : "Norton",
 *     "material_properties"      : {"YoungModulus" : "YOUNG_MODULUS", "NortonExponent" : 4.0},
 *     "parameters"               : {"epsilon" : 1.0e-12},
 *     "external_state_variables" : {"Temperature" : "TEMPERATURE"},
 *     "initial_state_variables"  : {"Porosity" : 0.01},
 *     "output_variables"         : {"ACCUMULATED_PLASTIC_STRAIN" : "EquivalentPlasticStrain"}
 * }
 * @endcode
 *   - "library", "behaviour": the file and the name of the behaviour.
 *   - "material_properties": numbers or names of variables of the properties of Kratos. YoungModulus, PoissonRatio, MassDensity,
 *     ShearModulus, BulkModulus, ThermalExpansion and YieldStrength have a default variable.
 *   - "parameters": they are global variables of the library, so all the materials with the same behaviour must have the same values.
 *   - "external_state_variables": numbers or names of nodal variables. By default, Temperature is TEMPERATURE, and 293.15 if the
 *     model does not have it.
 *   - "initial_state_variables": a number, or the components in the order and with the factors of MFront.
 *   - "output_variables": internal variables that the elements can print with the name of a variable of Kratos. The symmetric
 *     tensors are given as strains, with engineering shear components, or as stresses if the name of the variable has STRESS.
 *
 * INTERNAL_VARIABLES has all of them, as in MFront.
 */
template<UserMaterialHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) MGISConstitutiveLaw
    : public UserMaterialLaw<THypothesis>
{
public:
    using BaseType = UserMaterialLaw<THypothesis>;
    using StepData = typename BaseType::StepData;
    using GeometryType = typename BaseType::GeometryType;

    KRATOS_CLASS_POINTER_DEFINITION(MGISConstitutiveLaw);

    MGISConstitutiveLaw() = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    static Kratos::Parameters GetDefaultParameters();

    /// Names, types and sizes of the variables of a behaviour, and default values of its parameters
    static Kratos::Parameters GetBehaviourInformation(
        const std::string& rLibrary,
        const std::string& rBehaviour);

protected:
    bool IsConfigured() const override { return mpMaterial != nullptr; }

    bool IsFiniteStrain() const override;

    std::vector<double> GetInitialState() const override;

    bool Integrate(
        ConstitutiveLaw::Parameters& rValues,
        StepData& rData) const override;

    bool GetStateVariable(
        const std::vector<double>& rState,
        const Variable<double>& rVariable,
        double& rValue) const override;

    bool GetStateVariable(
        const std::vector<double>& rState,
        const Variable<Vector>& rVariable,
        Vector& rValue) const override;

private:
    struct Material;                                    /// The behaviour and the settings. It does not change, and all the points share it

    std::shared_ptr<const Material> mpMaterial;

    /// Reads the settings and loads the library
    void Configure(Kratos::Parameters Settings);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class MGISConstitutiveLaw

} // namespace Kratos

#endif // KRATOS_USE_MGIS
