// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_plane_stress_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_spectral_law_3d.h"
#include "custom_constitutive/thermal/finite_strains/hyperelasticity/generic_thermal_hyper_elastic_law_3d.h"

namespace Kratos
{

template<class TPotential, class TBaseLaw>
ConstitutiveLaw::Pointer GenericHyperElasticLawPlaneStress2D<TPotential, TBaseLaw>::Clone() const
{
    return Kratos::make_shared<GenericHyperElasticLawPlaneStress2D<TPotential, TBaseLaw>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
void GenericHyperElasticLawPlaneStress2D<TPotential, TBaseLaw>::GetLawFeatures(ConstitutiveLaw::Features& rFeatures)
{
    BaseType::GetLawFeatures(rFeatures);
    rFeatures.mOptions.Set(ConstitutiveLaw::THREE_DIMENSIONAL_LAW, false);
    rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRESS_LAW);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
int GenericHyperElasticLawPlaneStress2D<TPotential, TBaseLaw>::Check(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    const int check = BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);

    if constexpr (TPotential::RequiresFibres) {
        for (const auto* p_variable : {&FIBER_DIRECTION_1, &FIBER_DIRECTION_2}) {
            const auto& r_direction = rMaterialProperties[*p_variable];
            const double in_plane = std::hypot(r_direction[0], r_direction[1]);
            const double normal = std::abs(r_direction[2]);
            KRATOS_ERROR_IF(std::min(in_plane, normal) > 1.0e-12 * std::max(in_plane, normal)) << p_variable->Name() << " must be in the plane or normal to it in plane stress" << std::endl;
        }
    }

    return check;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
void GenericHyperElasticLawPlaneStress2D<TPotential, TBaseLaw>::CalculateKinematics(
    ConstitutiveLaw::Parameters& rValues,
    const bool UseProvidedStrain,
    const bool RequiresDeformationGradient,
    KinematicVariables& rKinematics
    ) const
{
    BaseType::CalculateKinematics(rValues, UseProvidedStrain, RequiresDeformationGradient, rKinematics);

    // The first guess is the isochoric deformation. Until now J is the determinant of the in-plane deformation gradient
    double c_33 = 1.0 / std::pow(rKinematics.J, 2);

    constexpr IndexType max_iterations = 50;
    constexpr double tolerance = 1.0e-8; // Before the last update, which squares the error. The round-off grows when the thickness is reduced
    VoigtVectorType stress;
    VoigtMatrixType constitutive_matrix;
    const auto update_kinematics = [&]() {
        rKinematics.Strain[2] = 0.5 * (c_33 - 1.0);
        Utilities::CalculateKinematicsFromStrain(rKinematics);
    };
    update_kinematics();
    bool is_converged = false;
    for (IndexType iteration = 0; iteration < max_iterations && !is_converged; ++iteration) {
        BaseType::CalculatePK2Response(rKinematics, rValues, true, true, stress, constitutive_matrix);

        // The update is limited to keep C33 > 0
        const double increment = - 2.0 * stress[2] / constitutive_matrix(2, 2);
        is_converged = std::abs(increment) <= tolerance * c_33;
        c_33 = std::max(0.25 * c_33, std::min(c_33 + increment, 4.0 * c_33));
        update_kinematics();
    }
    KRATOS_ERROR_IF_NOT(is_converged) << "The plane stress state has not been found. S33: " << stress[2] << ", C33: " << c_33 << std::endl;

    rKinematics.F(2, 2) = std::sqrt(rKinematics.C[2]);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, class TBaseLaw>
void GenericHyperElasticLawPlaneStress2D<TPotential, TBaseLaw>::CalculatePK2Response(
    const KinematicVariables& rKinematics,
    ConstitutiveLaw::Parameters& rValues,
    const bool ComputeStress,
    const bool ComputeConstitutiveMatrix,
    VoigtVectorType& rStress,
    VoigtMatrixType& rConstitutiveMatrix
    ) const
{
    BaseType::CalculatePK2Response(rKinematics, rValues, ComputeStress, ComputeConstitutiveMatrix, rStress, rConstitutiveMatrix);

    if (ComputeStress) {
        rStress[2] = 0.0;
    }
    if (ComputeConstitutiveMatrix) {
        // Static condensation of dS33 = 0
        const VoigtMatrixType original = rConstitutiveMatrix;
        for (IndexType i = 0; i < 6; ++i) {
            for (IndexType j = 0; j < 6; ++j) {
                rConstitutiveMatrix(i, j) = i == 2 || j == 2 ? 0.0 : original(i, j) - original(i, 2) * original(2, j) / original(2, 2);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

#define KRATOS_INSTANTIATE_LAW(TPotentialName, TBaseLaw) \
    template class GenericHyperElasticLawPlaneStress2D<TPotentialName##Potential, TBaseLaw<TPotentialName##Potential>>; \
    template class GenericHyperElasticLawPlaneStress2D<TPotentialName##Potential, GenericThermalHyperElasticLaw3D<TBaseLaw<TPotentialName##Potential>>>;
KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_INSTANTIATE_LAW)
#undef KRATOS_INSTANTIATE_LAW

} // namespace Kratos
