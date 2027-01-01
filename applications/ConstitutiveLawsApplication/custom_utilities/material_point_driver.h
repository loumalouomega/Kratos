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
#include <memory>

// Project includes
#include "containers/model.h"
#include "includes/constitutive_law.h"
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class MaterialPointDriver
 * @ingroup ConstitutiveLawsApplication
 * @brief Solves one material point under mixed strain and stress control
 * @details In each step the strain e is the solution of as many scalar conditions as strain components:
 *
 *     R(e) = Bs * sigma(e) + Be * e - L = 0
 *
 * where sigma is the Cauchy stress. A prescribed strain component has a row with one entry in Be, and a prescribed stress
 * one entry in Bs. The system is solved with the Newton-Raphson method and a line search. If it does not converge with the tangent
 * of the law, it is solved with the tangent computed by central differences.
 *
 * With "strain_measure" : "deformation_gradient" the unknowns are the components of a symmetric deformation gradient
 * (i.e. there is no rotation) minus the identity, also in Voigt notation with doubled shear components.
 *
 * The history of the law only changes in FinalizeStep.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) MaterialPointDriver
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(MaterialPointDriver);

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param rConstitutiveLaw The constitutive law. It is cloned
     * @param pProperties The material properties
     * @param Settings The settings, see GetDefaultParameters
     */
    MaterialPointDriver(
        const ConstitutiveLaw& rConstitutiveLaw,
        Properties::Pointer pProperties,
        Parameters Settings = Parameters());

    MaterialPointDriver(const MaterialPointDriver&) = delete;

    MaterialPointDriver& operator=(const MaterialPointDriver&) = delete;

    ///@}
    ///@name Operations
    ///@{

    /// Copy of the driver at the present state. The law is copied with Clone
    Pointer Clone() const;

    /// Copy of the driver at the present state. The law is saved to a serializer and loaded again, as in a restart
    Pointer RestartedCopy() const;

    /// Returns the value of the Check method of the law. It throws if the law does so
    int Check() const;

    /// Sets the time of the step to be solved. The time increment is the difference with the last finalised step
    void SetTime(const double Time);

    /// Sets the temperature of all the nodes
    void SetTemperature(const double Temperature);

    /// Sets the value of one of the nodal variables of the setting "nodal_variables" in all the nodes
    void SetNodalVariable(const Variable<double>& rVariable, const double Value);

    /// Sets the initial strain and stress of the law
    void SetInitialState(
        const Vector& rInitialStrain,
        const Vector& rInitialStress);

    /**
     * @brief Computes the stress of a strain without changing the history nor the state of the driver
     * @param rStrain The strain, with engineering shear components
     * @return The Cauchy stress
     */
    Vector CalculateStress(const Vector& rStrain);

    /**
     * @brief Computes the tangent given by the law, without changing the history nor the state of the driver
     * @param rStrain The strain, with engineering shear components
     */
    Matrix CalculateTangent(const Vector& rStrain);

    /**
     * @brief Computes the tangent with central differences, without changing the history nor the state of the driver
     * @param rStrain The strain, with engineering shear components
     * @param Perturbation The perturbation of each component. If it is zero, it is chosen from the size of the strain
     */
    Matrix CalculateNumericalTangent(
        const Vector& rStrain,
        const double Perturbation = 0.0);

    /**
     * @brief Relative difference between the tangent given by the law and its value with central differences
     * @details In finite strain, the tangent of CalculateMaterialResponsePK2 is the derivative of the second Piola-Kirchhoff
     * stress with respect to the Green-Lagrange strain. Those are the values compared, whatever stress the driver controls
     * @param rStrain The strain, with engineering shear components
     * @param Perturbation The perturbation of each component. If it is zero, it is chosen from the size of the strain
     */
    double CalculateTangentError(
        const Vector& rStrain,
        const double Perturbation = 0.0);

    /**
     * @brief Finds the strain that satisfies the conditions. The history does not change
     * @param rStressFactors The matrix Bs
     * @param rStrainFactors The matrix Be
     * @param rTarget The vector L
     * @return true if converged. If not, the strain and the stress are the ones of the last finalised step
     */
    bool SolveStep(
        const Matrix& rStressFactors,
        const Matrix& rStrainFactors,
        const Vector& rTarget);

    /// Commits the history of the law with the present strain
    void FinalizeStep();

    ///@}
    ///@name Access
    ///@{

    /// The law. Its history belongs to the last finalised step
    ConstitutiveLaw::Pointer pGetConstitutiveLaw() const;

    const Vector& GetStrain() const;

    const Vector& GetStress() const;

    const ProcessInfo& GetProcessInfo() const;

    /// Parameters of the law at the present strain. They are valid until the next call to the driver
    ConstitutiveLaw::Parameters& GetConstitutiveLawParameters();

    std::size_t GetNumberOfIterations() const;

    static Parameters GetDefaultParameters();

    ///@}

private:
    ///@name Member Variables
    ///@{

    Model mModel;                                       /// The model of the driver. It has one element
    ModelPart* mpModelPart = nullptr;                   /// The model part with the element
    Geometry<Node>::Pointer mpGeometry;                 /// The geometry of the element
    ConstitutiveLaw::Pointer mpConstitutiveLaw;         /// The law
    Properties::Pointer mpProperties;                   /// The material properties
    Parameters mSettings;                               /// The settings

    bool mIsFiniteStrain = false;                       /// If the deformation gradient is given to the law
    bool mIsLawInitialized = false;                     /// If InitializeMaterial has been called
    bool mIsStepInitialized = false;                    /// If InitializeMaterialResponse has been called in this step
    double mPreviousTime = 0.0;                         /// Time of the last finalised step
    double mTemperature = 0.0;                          /// Present temperature
    double mStiffness = 0.0;                            /// Reference stiffness that makes the conditions on stresses dimensionless
    std::size_t mNumberOfIterations = 0;                /// Iterations of the last step

    Vector mStrain;                                     /// Present strain
    Vector mStress;                                     /// Present stress
    Vector mPreviousStrain;                             /// Strain of the last finalised step
    Vector mPreviousStress;                             /// Stress of the last finalised step

    ConstitutiveLaw::Parameters mParameters;            /// Parameters given to the law. They point to the following variables
    Vector mParametersStrain;
    Vector mParametersStress;
    Matrix mParametersTangent;
    Matrix mDeformationGradient;
    Vector mShapeFunctions;
    Matrix mShapeFunctionsDerivatives;

    ///@}
    ///@name Private Operations
    ///@{

    /// Copies everything but the law
    Pointer CopyWithLaw(const ConstitutiveLaw& rConstitutiveLaw) const;

    /// Calls InitializeMaterial the first time and InitializeMaterialResponse once per step. It is not done in the constructor so Check can be called before
    void InitializeLawAndStep();

    /// Fills the parameters of the law
    void PrepareParameters(
        const Vector& rStrain,
        const bool ComputeTangent);

    bool SolveWithTangent(
        const Matrix& rStressFactors,
        const Matrix& rStrainFactors,
        const Vector& rTarget,
        const bool UseNumericalTangent);

    ///@}

}; // Class MaterialPointDriver

} // namespace Kratos
