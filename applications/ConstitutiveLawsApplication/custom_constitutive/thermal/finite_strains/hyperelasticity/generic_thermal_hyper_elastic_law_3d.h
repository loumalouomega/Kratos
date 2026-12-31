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
#include "includes/constitutive_law.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class GenericThermalHyperElasticLaw3D
 * @ingroup ConstitutiveLawsApplication
 * @brief Thermal version of the generic hyperelastic laws, based on the multiplicative decomposition F = Fe Ft
 * @details The thermal expansion is isotropic, Ft = t I. The thermal stretch t is the exponential of the integral of the
 * thermal expansion coefficient between the reference and the current temperature. With the elastic strain
 *      Ee = (E - Et) / t^2, with Et = (t^2 - 1) / 2 I
 * and the strain energy W(Ee), its stress Se = dW/dEe and its constitutive tensor CCe = dSe/dEe, given by TBaseLaw:
 *  - The strain energy per unit of undeformed volume is t^3 W, as W refers to the volume after the thermal expansion
 *  - S = t Se
 *  - CC = dS/dE = CCe / t
 *
 * The material properties are:
 *  - The ones of the strain energy. If they have an accessor (for example, a table) it is evaluated at each point.
 *  - REFERENCE_TEMPERATURE, which can be also given in the geometry. There is no thermal strain at this temperature.
 *  - THERMAL_EXPANSION_COEFFICIENT, or a table with its values for each TEMPERATURE. It is the derivative of the
 *    logarithm of the thermal stretch, not the mean coefficient from the reference temperature.
 *
 * The strains given by the law are the total ones. The derived 2D laws are the same as the ones without temperature.
 *
 * Reference: V.A. Lubarda, "Constitutive theories based on the multiplicative decomposition of deformation gradient:
 * Thermoelasticity, elastoplasticity, and biomechanics". Applied Mechanics Reviews 57(2), 95-108 (2004), section 2.
 * @tparam TBaseLaw The 3D law without temperature, GenericHyperElasticLaw3D or GenericHyperElasticSpectralLaw3D
 * @author Vicente Mataix Ferrandiz
 */
template<class TBaseLaw>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) GenericThermalHyperElasticLaw3D
    : public TBaseLaw
{
public:
    ///@name Type Definitions
    ///@{

    /// The definition of the CL base class
    using BaseType = TBaseLaw;

    using typename BaseType::PotentialType;
    using typename BaseType::Utilities;
    using typename BaseType::KinematicVariables;
    using typename BaseType::VoigtVectorType;
    using typename BaseType::VoigtMatrixType;

    /// Pointer definition of GenericThermalHyperElasticLaw3D
    KRATOS_CLASS_POINTER_DEFINITION(GenericThermalHyperElasticLaw3D);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Clone operation
     */
    ConstitutiveLaw::Pointer Clone() const override;

    /**
     * @brief Reads the reference temperature
     * @param rMaterialProperties The properties of the material
     * @param rElementGeometry The geometry of the element
     * @param rShapeFunctionsValues The shape functions in the integration point
     */
    void InitializeMaterial(
        const Properties& rMaterialProperties,
        const ConstitutiveLaw::GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues
        ) override;

    /**
     * @brief This function provides the place to perform checks on the completeness of the input
     * @param rMaterialProperties The properties of the material
     * @param rElementGeometry The geometry of the element
     * @param rCurrentProcessInfo The current process info instance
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
     * @brief Computes the strain energy per unit of undeformed volume
     */
    double CalculateStrainEnergy(
        const KinematicVariables& rKinematics,
        ConstitutiveLaw::Parameters& rValues
        ) const override;

    /**
     * @brief Returns the material parameters of the strain energy potential at the current temperature
     */
    typename PotentialType::ParametersType GetPotentialParameters(ConstitutiveLaw::Parameters& rValues) const override;

    /**
     * @brief Computes the PK2 stress and the material constitutive matrix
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
    ///@name Member Variables
    ///@{

    double mReferenceTemperature = 0.0; /// The temperature without thermal strain

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief Computes the logarithm of the thermal stretch, that is, the integral of the thermal expansion coefficient
     */
    double CalculateLogarithmicThermalStretch(ConstitutiveLaw::Parameters& rValues) const;

    /**
     * @brief Computes the kinematic variables of the elastic part of the deformation, except the deformation gradient
     */
    static void CalculateElasticKinematics(
        const KinematicVariables& rKinematics,
        const double LogarithmicThermalStretch,
        KinematicVariables& rElasticKinematics
        );

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
        rSerializer.save("ReferenceTemperature", mReferenceTemperature);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
        rSerializer.load("ReferenceTemperature", mReferenceTemperature);
    }

    ///@}

}; // Class GenericThermalHyperElasticLaw3D

///@}
} // namespace Kratos
