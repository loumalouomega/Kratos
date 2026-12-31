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

// Application includes
#include "custom_utilities/hyperelastic_invariants_utilities.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class GenericHyperElasticLaw3D
 * @ingroup ConstitutiveLawsApplication
 * @brief Finite strain hyperelastic law for any strain energy written in terms of the invariants of C = F^T F
 * @details The strain energy and its derivatives with respect to the invariants are provided by TPotential, which is
 * generated with SymPy (see python_scripts/symbolic_generation/hyperelastic_potentials). The stresses and the
 * constitutive tensors are computed by HyperElasticInvariantsUtilities, which is common for all the potentials.
 *
 * As in the other hyperelastic laws of the application:
 *  - The strain is the Green-Lagrange one in the PK1 and PK2 responses and the Almansi one in the Kirchhoff and
 *    Cauchy responses. It is computed from the deformation gradient unless USE_ELEMENT_PROVIDED_STRAIN is set, in
 *    which case the provided strain is always the Green-Lagrange one.
 *  - The constitutive matrix of the PK1 response is the PK2 one, and the PK1 stress vector only has the upper triangle
 *    of the (non symmetric) tensor.
 *
 * The anisotropic potentials need the fibre directions in the undeformed configuration, FIBER_DIRECTION_1 and
 * FIBER_DIRECTION_2. As the rest of the input, they refer to the axes in which the element gives the deformation gradient.
 *
 * All the calculations are done in 3D. The derived 2D laws only choose which components are read and written.
 * @tparam TPotential The strain energy potential
 * @author Vicente Mataix Ferrandiz
 */
template<class TPotential>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) GenericHyperElasticLaw3D
    : public ConstitutiveLaw
{
public:
    ///@name Type Definitions
    ///@{

    /// The definition of the CL base class
    using BaseType = ConstitutiveLaw;

    /// The definition of the size type
    using SizeType = std::size_t;

    /// The definition of the index type
    using IndexType = std::size_t;

    /// The definition of the strain energy potential
    using PotentialType = TPotential;

    /// The definition of the tensor algebra and its containers
    using Utilities = HyperElasticInvariantsUtilities;
    using KinematicVariables = Utilities::KinematicVariables;
    using VoigtVectorType = Utilities::VoigtVectorType;
    using VoigtMatrixType = Utilities::VoigtMatrixType;

    /// Static definition of the dimension
    static constexpr SizeType Dimension = 3;

    /// Static definition of the VoigtSize
    static constexpr SizeType VoigtSize = 6;

    /// Pointer definition of GenericHyperElasticLaw3D
    KRATOS_CLASS_POINTER_DEFINITION(GenericHyperElasticLaw3D);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor
    GenericHyperElasticLaw3D() = default;

    /// Copy constructor
    GenericHyperElasticLaw3D(const GenericHyperElasticLaw3D& rOther) = default;

    /// Destructor
    ~GenericHyperElasticLaw3D() override = default;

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
    void GetLawFeatures(Features& rFeatures) override;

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
     * @brief Returns the expected strain measure of this constitutive law
     */
    StrainMeasure GetStrainMeasure() override
    {
        return StrainMeasure_GreenLagrange;
    }

    /**
     * @brief Returns the stress measure of this constitutive law
     */
    StressMeasure GetStressMeasure() override
    {
        return StressMeasure_PK2;
    }

    /**
     * @brief Computes the material response in terms of the 1st Piola-Kirchhoff stress
     * @param rValues The internal values of the law
     */
    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;

    /**
     * @brief Computes the material response in terms of the 2nd Piola-Kirchhoff stress
     * @param rValues The internal values of the law
     */
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;

    /**
     * @brief Computes the material response in terms of the Kirchhoff stress
     * @param rValues The internal values of the law
     */
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;

    /**
     * @brief Computes the material response in terms of the Cauchy stress
     * @param rValues The internal values of the law
     */
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    /**
     * @brief The law does not have internal variables, so there is nothing to initialize
     */
    bool RequiresInitializeMaterialResponse() override
    {
        return false;
    }

    /**
     * @brief The law does not have internal variables, so there is nothing to finalize
     */
    bool RequiresFinalizeMaterialResponse() override
    {
        return false;
    }

    /**
     * @brief It calculates the value of a specified variable (double)
     * @details Available variables: STRAIN_ENERGY (per unit of undeformed volume)
     * @param rParameterValues The needed parameters for the CL calculation. The deformation gradient is always used
     * @param rThisVariable The variable to be returned
     * @param rValue The value of the specified variable
     */
    double& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<double>& rThisVariable,
        double& rValue
        ) override;

    /**
     * @brief It calculates the value of a specified variable (Vector)
     * @details Available variables: STRAIN, GREEN_LAGRANGE_STRAIN_VECTOR, ALMANSI_STRAIN_VECTOR, HENCKY_STRAIN_VECTOR,
     * BIOT_STRAIN_VECTOR, STRESSES, PK2_STRESS_VECTOR, KIRCHHOFF_STRESS_VECTOR and CAUCHY_STRESS_VECTOR
     * @param rParameterValues The needed parameters for the CL calculation. The deformation gradient is always used
     * @param rThisVariable The variable to be returned
     * @param rValue The value of the specified variable
     */
    Vector& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<Vector>& rThisVariable,
        Vector& rValue
        ) override;

    /**
     * @brief It calculates the value of a specified variable (Matrix)
     * @details Available variables: GREEN_LAGRANGE_STRAIN_TENSOR, ALMANSI_STRAIN_TENSOR, CONSTITUTIVE_MATRIX,
     * CONSTITUTIVE_MATRIX_PK2 and CONSTITUTIVE_MATRIX_KIRCHHOFF
     * @param rParameterValues The needed parameters for the CL calculation. The deformation gradient is always used
     * @param rThisVariable The variable to be returned
     * @param rValue The value of the specified variable
     */
    Matrix& CalculateValue(
        ConstitutiveLaw::Parameters& rParameterValues,
        const Variable<Matrix>& rThisVariable,
        Matrix& rValue
        ) override;

    /**
     * @brief This function provides the place to perform checks on the completeness of the input
     * @param rMaterialProperties The properties of the material
     * @param rElementGeometry The geometry of the element
     * @param rCurrentProcessInfo The current process info instance
     */
    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    ///@}

protected:
    ///@name Protected Operations
    ///@{

    /**
     * @brief The position in the 3D Voigt notation of each one of the components of the law
     */
    virtual IndexType GetVoigtComponent(const IndexType Component) const
    {
        return Component;
    }

    /**
     * @brief Computes the kinematic variables from the input of the law
     * @param rValues The internal values of the law
     * @param UseProvidedStrain If the strain is the one provided by the element
     * @param RequiresDeformationGradient If the deformation gradient is needed even if the strain is provided
     * @param rKinematics The kinematic variables
     */
    virtual void CalculateKinematics(
        ConstitutiveLaw::Parameters& rValues,
        const bool UseProvidedStrain,
        const bool RequiresDeformationGradient,
        KinematicVariables& rKinematics
        ) const;

    /**
     * @brief Computes the strain energy per unit of undeformed volume
     * @param rKinematics The kinematic variables
     * @param rValues The internal values of the law
     */
    virtual double CalculateStrainEnergy(
        const KinematicVariables& rKinematics,
        ConstitutiveLaw::Parameters& rValues
        ) const;

    /**
     * @brief Returns the material parameters of the strain energy potential
     * @param rValues The internal values of the law
     */
    virtual typename TPotential::ParametersType GetPotentialParameters(ConstitutiveLaw::Parameters& rValues) const
    {
        return TPotential::GetParameters(rValues.GetMaterialProperties());
    }

    /**
     * @brief The ratio between the Kirchhoff and the Cauchy stresses, that is, the determinant of the deformation gradient
     */
    virtual double GetVolumeRatio(const KinematicVariables& rKinematics) const
    {
        return rKinematics.J;
    }

    /**
     * @brief Computes the PK2 stress and the material constitutive matrix
     * @param rKinematics The kinematic variables
     * @param rValues The internal values of the law
     * @param ComputeStress If the stress is computed
     * @param ComputeConstitutiveMatrix If the constitutive matrix is computed
     * @param rStress The PK2 stress
     * @param rConstitutiveMatrix The constitutive matrix
     */
    virtual void CalculatePK2Response(
        const KinematicVariables& rKinematics,
        ConstitutiveLaw::Parameters& rValues,
        const bool ComputeStress,
        const bool ComputeConstitutiveMatrix,
        VoigtVectorType& rStress,
        VoigtMatrixType& rConstitutiveMatrix
        ) const;

    ///@}

private:
    ///@name Private Operations
    ///@{

    /**
     * @brief Computes the material response, in the requested stress measure
     * @param rValues The internal values of the law
     * @param RequestedMeasure The stress measure
     */
    void CalculateResponse(
        ConstitutiveLaw::Parameters& rValues,
        const StressMeasure RequestedMeasure
        ) const;

    /**
     * @brief Computes the stress and the constitutive matrix in the requested stress measure
     */
    void CalculateStressResponse(
        const KinematicVariables& rKinematics,
        ConstitutiveLaw::Parameters& rValues,
        const StressMeasure RequestedMeasure,
        const bool ComputeStress,
        const bool ComputeConstitutiveMatrix,
        VoigtVectorType& rStress,
        VoigtMatrixType& rConstitutiveMatrix
        ) const;

    /**
     * @brief Writes the components of the law of a 3D vector
     */
    void WriteVector(const VoigtVectorType& rInput, Vector& rOutput) const;

    /**
     * @brief Writes the components of the law of a 3D matrix
     */
    void WriteMatrix(const VoigtMatrixType& rInput, Matrix& rOutput) const;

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

}; // Class GenericHyperElasticLaw3D

///@}
} // namespace Kratos
