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
 * @class GenericHyperElasticSpectralLaw3D
 * @ingroup ConstitutiveLawsApplication
 * @brief Finite strain hyperelastic law for any strain energy written in terms of the principal stretches
 * @details With the eigenvectors N_a of C and the principal PK2 stresses S_a = 1/lambda_a dW/dlambda_a
 *      S  = sum_a S_a N_a x N_a
 *      CC = sum_ab 1/lambda_b dS_a/dlambda_b N_a x N_a x N_b x N_b
 *         + sum_a!=b (S_b - S_a) / (lambda_b^2 - lambda_a^2) (N_a x N_b x N_a x N_b + N_a x N_b x N_b x N_a)
 * The last quotient is replaced by its limit when two stretches are almost equal. The strain energy and its derivatives
 * are provided by TPotential, which is generated with SymPy.
 * @tparam TPotential The strain energy potential
 * @author Vicente Mataix Ferrandiz
 */
template<class TPotential>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) GenericHyperElasticSpectralLaw3D
    : public GenericHyperElasticLaw3D<TPotential>
{
public:
    ///@name Type Definitions
    ///@{

    /// The definition of the CL base class
    using BaseType = GenericHyperElasticLaw3D<TPotential>;

    using typename BaseType::SizeType;
    using typename BaseType::IndexType;
    using typename BaseType::Utilities;
    using typename BaseType::KinematicVariables;
    using typename BaseType::VoigtVectorType;
    using typename BaseType::VoigtMatrixType;

    /// The difference between stretches below which the limit of the quotient is used. The error of the quotient is
    /// proportional to the machine precision divided by it, and the error of the limit is proportional to its square
    static constexpr double StretchTolerance = 1.0e-5;

    /// Pointer definition of GenericHyperElasticSpectralLaw3D
    KRATOS_CLASS_POINTER_DEFINITION(GenericHyperElasticSpectralLaw3D);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Clone operation
     */
    ConstitutiveLaw::Pointer Clone() const override;

    ///@}

protected:
    ///@name Protected Operations
    ///@{

    /**
     * @brief Computes the strain energy per unit of undeformed volume
     */
    double CalculateStrainEnergy(
        const KinematicVariables& rKinematics,
        const Properties& rMaterialProperties
        ) const override;

    /**
     * @brief Computes the PK2 stress and the material constitutive matrix
     */
    void CalculatePK2Response(
        const KinematicVariables& rKinematics,
        const Properties& rMaterialProperties,
        const bool ComputeStress,
        const bool ComputeConstitutiveMatrix,
        VoigtVectorType& rStress,
        VoigtMatrixType& rConstitutiveMatrix
        ) const override;

    ///@}

private:
    ///@name Private Operations
    ///@{

    /**
     * @brief Computes the principal stretches and directions
     * @param rKinematics The kinematic variables
     * @param rStretches The principal stretches
     * @param rDirections The principal directions of C, by columns
     */
    static void CalculatePrincipalStretches(
        const KinematicVariables& rKinematics,
        array_1d<double, 3>& rStretches,
        BoundedMatrix<double, 3, 3>& rDirections
        );

    ///@}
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

}; // Class GenericHyperElasticSpectralLaw3D

///@}
} // namespace Kratos
