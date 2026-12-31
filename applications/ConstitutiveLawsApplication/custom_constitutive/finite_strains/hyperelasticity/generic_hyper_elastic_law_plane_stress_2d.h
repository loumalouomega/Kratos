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

#pragma once

// System includes

// External includes

// Project includes

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_3d.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class GenericHyperElasticLawPlaneStress2D
 * @ingroup ConstitutiveLawsApplication
 * @brief Plane stress version of GenericHyperElasticLaw3D, with the components 11, 22 and 12
 * @details The stretch of the thickness is computed with a local Newton-Raphson loop such that S33 = 0, and the constitutive
 * matrix is condensed accordingly.
 *
 * As in KirchhoffSaintVenantPlaneStress2DLaw, the Kirchhoff stress is divided by the determinant of the in-plane
 * deformation gradient to compute the Cauchy one. This is the stress that is in equilibrium in an updated Lagrangian
 * element, which integrates over the current area with the undeformed thickness. The true Cauchy stress is obtained
 * dividing it by the stretch of the thickness.
 * @tparam TPotential The strain energy potential
 * @tparam TBaseLaw The 3D law, GenericHyperElasticLaw3D, GenericHyperElasticSpectralLaw3D or their thermal version
 * @author Vicente Mataix Ferrandiz
 */
template<class TPotential, class TBaseLaw = GenericHyperElasticLaw3D<TPotential>>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) GenericHyperElasticLawPlaneStress2D
    : public TBaseLaw
{
public:
    ///@name Type Definitions
    ///@{

    /// The definition of the CL base class
    using BaseType = TBaseLaw;

    using typename BaseType::SizeType;
    using typename BaseType::IndexType;
    using typename BaseType::Utilities;
    using typename BaseType::KinematicVariables;
    using typename BaseType::VoigtVectorType;
    using typename BaseType::VoigtMatrixType;

    /// Static definition of the dimension
    static constexpr SizeType Dimension = 2;

    /// Static definition of the VoigtSize
    static constexpr SizeType VoigtSize = 3;

    /// Pointer definition of GenericHyperElasticLawPlaneStress2D
    KRATOS_CLASS_POINTER_DEFINITION(GenericHyperElasticLawPlaneStress2D);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Clone operation
     */
    ConstitutiveLaw::Pointer Clone() const override;

    /**
     * @brief This function is designed to be called once to check compatibility with element
     * @param rFeatures The Features of the law
     */
    void GetLawFeatures(ConstitutiveLaw::Features& rFeatures) override;

    /**
     * @brief Dimension of the law
     */
    SizeType WorkingSpaceDimension() override
    {
        return Dimension;
    }

    /**
     * @brief Voigt tensor size
     */
    SizeType GetStrainSize() const override
    {
        return VoigtSize;
    }

    /**
     * @brief This function provides the place to perform checks on the completeness of the input
     * @details The fibres must be in the plane or normal to it, otherwise the plane stress state does not exist
     */
    int Check(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    ///@}

protected:
    ///@name Protected Operations
    ///@{

    /**
     * @brief The components are 11, 22 and 12
     */
    IndexType GetVoigtComponent(const IndexType Component) const override
    {
        return Component < 2 ? Component : 3;
    }

    /**
     * @brief Computes the kinematic variables from the input of the law, including the stretch of the thickness
     */
    void CalculateKinematics(
        ConstitutiveLaw::Parameters& rValues,
        const bool UseProvidedStrain,
        const bool RequiresDeformationGradient,
        KinematicVariables& rKinematics
        ) const override;

    /**
     * @brief The determinant of the in-plane deformation gradient
     */
    double GetVolumeRatio(const KinematicVariables& rKinematics) const override
    {
        return rKinematics.J / rKinematics.F(2, 2);
    }

    /**
     * @brief Computes the PK2 stress and the condensed constitutive matrix
     */
    void CalculatePK2Response(
        const KinematicVariables& rKinematics,
        ConstitutiveLaw::Parameters& rValues,
        const bool ComputeStress,
        const bool ComputeConstitutiveMatrix,
        VoigtVectorType& rStress,
        VoigtMatrixType& rConstitutiveMatrix
        ) const override;

    ///@}

private:
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    }

    ///@}

}; // Class GenericHyperElasticLawPlaneStress2D

///@}
} // namespace Kratos
