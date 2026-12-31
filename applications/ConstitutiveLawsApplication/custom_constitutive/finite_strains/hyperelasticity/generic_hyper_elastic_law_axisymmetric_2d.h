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
 * @class GenericHyperElasticLawAxisymmetric2D
 * @ingroup ConstitutiveLawsApplication
 * @brief Axisymmetric version of GenericHyperElasticLaw3D, with the components 11, 22, 33 and 12
 * @details The direction 3 is the circumferential one, so the deformation gradient must be a 3x3 matrix with F33 = r/R
 * @tparam TPotential The strain energy potential
 * @tparam TBaseLaw The 3D law, GenericHyperElasticLaw3D, GenericHyperElasticSpectralLaw3D or their thermal version
 * @author Vicente Mataix Ferrandiz
 */
template<class TPotential, class TBaseLaw = GenericHyperElasticLaw3D<TPotential>>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) GenericHyperElasticLawAxisymmetric2D
    : public TBaseLaw
{
public:
    ///@name Type Definitions
    ///@{

    /// The definition of the CL base class
    using BaseType = TBaseLaw;

    using typename BaseType::SizeType;
    using typename BaseType::KinematicVariables;

    /// Static definition of the dimension
    static constexpr SizeType Dimension = 2;

    /// Static definition of the VoigtSize
    static constexpr SizeType VoigtSize = 4;

    /// Pointer definition of GenericHyperElasticLawAxisymmetric2D
    KRATOS_CLASS_POINTER_DEFINITION(GenericHyperElasticLawAxisymmetric2D);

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

    ///@}

protected:
    ///@name Protected Operations
    ///@{

    /**
     * @brief Computes the kinematic variables from the input of the law
     */
    void CalculateKinematics(
        ConstitutiveLaw::Parameters& rValues,
        const bool UseProvidedStrain,
        const bool RequiresDeformationGradient,
        KinematicVariables& rKinematics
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

}; // Class GenericHyperElasticLawAxisymmetric2D

///@}
} // namespace Kratos
