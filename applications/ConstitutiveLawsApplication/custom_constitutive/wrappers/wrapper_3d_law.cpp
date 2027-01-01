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
// Project includes
#include "includes/kratos_components.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/wrappers/wrapper_3d_law.h"

namespace Kratos
{

template<std::size_t TVoigtSize>
int Wrapper3DLaw<TVoigtSize>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_ERROR_IF_NOT(mpBaseLaw) << "The law needs the setting \"base_law\" in the material file, with the name of a three-dimensional law." << std::endl;
    KRATOS_ERROR_IF(mpBaseLaw->GetStrainSize() != GetBaseStrainSize()) << "The strain of the base law must have " << GetBaseStrainSize()
        << " components, but it has " << mpBaseLaw->GetStrainSize() << "." << std::endl;
    return mpBaseLaw->Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer Wrapper3DLaw<TVoigtSize>::CreateBaseLaw(
    Kratos::Parameters Settings,
    const Properties& rProperties,
    const SizeType StrainSize) const
{
    if (!Settings.Has("base_law")) return mpBaseLaw ? mpBaseLaw->Clone() : nullptr;
    return CreateLawFromSettings(Settings, rProperties, StrainSize);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
ConstitutiveLaw::Pointer Wrapper3DLaw<TVoigtSize>::CreateLawFromSettings(
    Kratos::Parameters Settings,
    const Properties& rProperties,
    const SizeType StrainSize)
{
    Kratos::Parameters base_law_settings = Settings["base_law"];
    if (base_law_settings.IsString()) {
        const std::string name = base_law_settings.GetString();
        base_law_settings = Kratos::Parameters(R"({"name" : ""})");
        base_law_settings["name"].SetString(name);
    }
    // The name can have the name of the application before, as in the rest of the material file
    std::string name = base_law_settings["name"].GetString();
    name = name.substr(name.find_last_of('.') + 1);
    base_law_settings["name"].SetString(name);
    KRATOS_ERROR_IF_NOT(KratosComponents<ConstitutiveLaw>::Has(name)) << "The base law \"" << name << "\" is not registered." << std::endl;
    auto p_law = KratosComponents<ConstitutiveLaw>::Get(name).Create(base_law_settings, rProperties);
    KRATOS_ERROR_IF(p_law->GetStrainSize() != StrainSize) << "The strain of the base law must have " << StrainSize << " components, but the one of \"" << name
        << "\" has " << p_law->GetStrainSize() << "." << std::endl;
    return p_law;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
ConstitutiveLaw::Parameters Wrapper3DLaw<TVoigtSize>::CreateParameters3D(
    ConstitutiveLaw::Parameters& rValues,
    Data3D& rData) const
{
    rData.DeformationGradient = IdentityMatrix(3);
    rData.DeterminantF = 1.0;
    if (rValues.IsSetDeformationGradientF()) {
        const Matrix& r_F = rValues.GetDeformationGradientF();
        for (std::size_t i = 0; i < r_F.size1(); ++i) {
            for (std::size_t j = 0; j < r_F.size2(); ++j) rData.DeformationGradient(i, j) = r_F(i, j);
        }
        rData.DeterminantF = MathUtils<double>::Det(rData.DeformationGradient);
    }
    rData.Strain = ZeroVector(6);
    rData.Stress = ZeroVector(6);
    rData.Tangent = ZeroMatrix(6, 6);

    ConstitutiveLaw::Parameters values_3d(rValues);
    values_3d.SetDeformationGradientF(rData.DeformationGradient);
    values_3d.SetDeterminantF(rData.DeterminantF);
    values_3d.SetStrainVector(rData.Strain);
    values_3d.SetStressVector(rData.Stress);
    values_3d.SetConstitutiveMatrix(rData.Tangent);
    return values_3d;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void Wrapper3DLaw<TVoigtSize>::UpdateInitialState()
{
    if (!this->HasInitialState()) return;
    const auto& r_initial_state = this->GetInitialState();
    const Vector& r_initial_strain = r_initial_state.GetInitialStrainVector();
    const Vector& r_initial_stress = r_initial_state.GetInitialStressVector();
    Vector initial_strain = ZeroVector(6), initial_stress = ZeroVector(6);
    for (std::size_t i = 0; i < std::min(TVoigtSize, r_initial_strain.size()); ++i) initial_strain[GetIndex3D(i)] = r_initial_strain[i];
    for (std::size_t i = 0; i < std::min(TVoigtSize, r_initial_stress.size()); ++i) initial_stress[GetIndex3D(i)] = r_initial_stress[i];
    mpBaseLaw->SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain, initial_stress));
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void Wrapper3DLaw<TVoigtSize>::ReduceVector(const Vector& rVector3D, Vector& rVector)
{
    if (rVector.size() != TVoigtSize) rVector.resize(TVoigtSize, false);
    for (std::size_t i = 0; i < TVoigtSize; ++i) rVector[i] = rVector3D[GetIndex3D(i)];
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void Wrapper3DLaw<TVoigtSize>::ReduceMatrix(const Matrix& rMatrix3D, Matrix& rMatrix)
{
    if (rMatrix.size1() != TVoigtSize || rMatrix.size2() != TVoigtSize) rMatrix.resize(TVoigtSize, TVoigtSize, false);
    for (std::size_t i = 0; i < TVoigtSize; ++i) {
        for (std::size_t j = 0; j < TVoigtSize; ++j) rMatrix(i, j) = rMatrix3D(GetIndex3D(i), GetIndex3D(j));
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TVoigtSize>
void Wrapper3DLaw<TVoigtSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, ConstitutiveLaw)
    rSerializer.save("BaseLaw", mpBaseLaw);
}

template<std::size_t TVoigtSize>
void Wrapper3DLaw<TVoigtSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, ConstitutiveLaw)
    mpBaseLaw = nullptr;
    rSerializer.load("BaseLaw", mpBaseLaw);
}

/***********************************************************************************/
/***********************************************************************************/

template class Wrapper3DLaw<1>;
template class Wrapper3DLaw<3>;
template class Wrapper3DLaw<4>;
template class Wrapper3DLaw<6>;

} // namespace Kratos
