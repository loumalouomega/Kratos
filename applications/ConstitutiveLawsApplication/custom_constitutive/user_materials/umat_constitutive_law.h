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

// Application includes
#include "custom_constitutive/user_materials/user_material_law.h"

namespace Kratos
{

/**
 * @class UmatConstitutiveLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Constitutive law in a compiled library with the UMAT subroutine of the Abaqus convention
 * @details All the arguments of the subroutine have a value:
 *   - STRESS, STATEV, STRAN, DSTRAN: components xx, yy, zz, xy, xz, yz, with engineering shear strains. In plane strain and
 *     axisymmetric, NDI = 3 and NSHR = 1, and in plane stress, NDI = 2 and NSHR = 1.
 *   - DDSDDE: derivative of the stress increment with respect to the strain increment. In finite strain, the one of the Jaumann rate
 *     of the Kirchhoff stress divided by the Jacobian. It can be unsymmetric.
 *   - TIME: step and total time at the start of the step. Kratos does not have steps with their own time, and both are the same.
 *   - TEMP, DTEMP, PREDEF, DPRED: temperature and the "predefined_fields", interpolated from the nodes.
 *   - COORDS: present coordinates of the integration point.
 *   - CELENT: REGULARIZATION_LENGTH of the properties or, without it, the root of the size of the element.
 *   - DROT, DFGRD0, DFGRD1: in finite strain, the rotation increment of T.J.R. Hughes, J. Winget, Finite rotation effects in
 *     numerical integration of rate constitutive equations arising in large-deformation analysis, Int. J. Numer. Meth. Engng. 15,
 *     1980, and the deformation gradients. STRESS and STRAN are already rotated with DROT. In small strain, the identity.
 *   - NOEL is the Id of the geometry, as the laws do not know the one of the element, or zero if the geometry has an automatic Id.
 *     NPT is the number of the integration point with the default integration method, or zero if it has other one.
 *   - LAYER = KSPT = KSTEP = 1, and KINC is the number of the step.
 *   - PNEWDT: a value less than one is a failure of the integration, see UserMaterialLaw.
 *   - SSE, SPD, SCD: STRAIN_ENERGY is the first one, and DISSIPATION the sum of the other two.
 *   - RPL, DDSDDT, DRPLDE, DRPLDT: they have their own memory, and their values are not used.
 *
 * The subroutine can not call the ones of Abaqus (XIT, ROTSIG, SINV...), unless the library has them.
 *
 * The settings of the law are:
 * @code
 * "constitutive_law" : {
 *     "name"                      : "Umat3DLaw",
 *     "library"                   : "path/libname.so",   // The prefix and the suffix are optional
 *     "function"                  : "umat",              // Also searched with the changes of the Fortran compilers
 *     "material_name"             : "MATERIAL",
 *     "properties"                : [210.0e9, 0.3],      // Numbers or names of variables of the properties
 *     "number_of_state_variables" : 0,
 *     "initial_state_variables"   : [],                  // Zero by default
 *     "finite_strain"             : false,
 *     "temperature"               : "TEMPERATURE",       // Name of a variable, or a number
 *     "predefined_fields"         : []                   // Names of variables, or numbers
 * }
 * @endcode
 */
template<UserMaterialHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) UmatConstitutiveLaw
    : public UserMaterialLaw<THypothesis>
{
public:
    using BaseType = UserMaterialLaw<THypothesis>;
    using StepData = typename BaseType::StepData;
    using Tensor = typename BaseType::Tensor;
    using VoigtVector = typename BaseType::VoigtVector;
    using GeometryType = typename BaseType::GeometryType;

    /// The subroutine. Fortran gives the lengths of the strings after the arguments
    using UmatFunction = void (*)(
        double* STRESS, double* STATEV, double* DDSDDE, double* SSE, double* SPD, double* SCD,
        double* RPL, double* DDSDDT, double* DRPLDE, double* DRPLDT,
        const double* STRAN, const double* DSTRAN, const double* TIME, const double* DTIME,
        const double* TEMP, const double* DTEMP, const double* PREDEF, const double* DPRED, const char* CMNAME,
        const int* NDI, const int* NSHR, const int* NTENS, const int* NSTATV, const double* PROPS, const int* NPROPS,
        const double* COORDS, const double* DROT, double* PNEWDT, const double* CELENT, const double* DFGRD0, const double* DFGRD1,
        const int* NOEL, const int* NPT, const int* LAYER, const int* KSPT, const int* KSTEP, const int* KINC,
        std::size_t CMNAME_LENGTH);

    KRATOS_CLASS_POINTER_DEFINITION(UmatConstitutiveLaw);

    UmatConstitutiveLaw() = default;

    ConstitutiveLaw::Pointer Clone() const override;

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ConstitutiveLaw::Pointer Create(
        Kratos::Parameters NewParameters,
        const Properties& rProperties) const override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    static Kratos::Parameters GetDefaultParameters();

protected:
    bool IsConfigured() const override { return mpFunction != nullptr; }

    bool IsFiniteStrain() const override { return mIsFiniteStrain; }

    std::vector<double> GetInitialState() const override { return mInitialState; }

    bool Integrate(
        ConstitutiveLaw::Parameters& rValues,
        StepData& rData) const override;

private:
    std::string mSettings;                              /// The settings of the material, for the restart
    UmatFunction mpFunction = nullptr;
    std::string mMaterialName;                          /// With 80 characters
    bool mIsFiniteStrain = false;
    std::vector<typename BaseType::Field> mProperties;
    std::vector<double> mInitialState;
    double mCharacteristicLength = 0.0;
    int mPointNumber = 0;

    /// Reads the settings and loads the library
    void Configure(Kratos::Parameters Settings);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class UmatConstitutiveLaw

} // namespace Kratos
