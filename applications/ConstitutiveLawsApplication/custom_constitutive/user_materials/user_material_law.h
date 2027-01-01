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
#include <vector>

// Application includes
#include "custom_constitutive/small_strains/small_strain_model_law.h"
#include "custom_utilities/logarithmic_strain_utilities.h"

namespace Kratos
{

/// Assumptions that a compiled law can work with
enum class UserMaterialHypothesis
{
    ThreeDimensional,
    PlaneStrain,
    PlaneStress,
    Axisymmetric
};

/**
 * @class UserMaterialLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Common part of the laws whose equations are in a compiled library given by the user
 * @details It translates between Kratos and the compiled law: kinematics, stress measures, external fields, history and
 * failures. The derived class has one function, Integrate, that calls the library with the data of the step.
 *
 * All the vectors of StepData have the six components of Kratos (xx, yy, zz, xy, yz, xz), with engineering shear strains.
 * In finite strain the response is the second Piola-Kirchhoff stress and its derivative with respect to the Green-Lagrange
 * strain. The other stress measures are calculated here.
 *
 * The history only changes in FinalizeMaterialResponse. If the library says that it has not converged, the law throws an error.
 * When LOCAL_INTEGRATION_FAILURE_ALLOWED is true in the ProcessInfo, it returns the last stress and the elastic
 * tangent instead, and LOCAL_INTEGRATION_FAILED is true until the next successful integration, so the strategy can repeat the
 * step with a smaller increment.
 *
 * The axes of the law are the ones of the strain given by the element.
 *
 * @tparam THypothesis The assumption of the elements that use the law
 */
template<UserMaterialHypothesis THypothesis>
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) UserMaterialLaw
    : public SmallStrainModelLaw<THypothesis == UserMaterialHypothesis::ThreeDimensional ? 6 : (THypothesis == UserMaterialHypothesis::Axisymmetric ? 4 : 3)>
{
public:
    ///@name Type Definitions
    ///@{

    /// Size of the vectors of the element
    static constexpr std::size_t VoigtSize = THypothesis == UserMaterialHypothesis::ThreeDimensional ? 6 : (THypothesis == UserMaterialHypothesis::Axisymmetric ? 4 : 3);

    using BaseType = SmallStrainModelLaw<VoigtSize>;
    using VoigtVector = typename BaseType::ModelStrainType;
    using VoigtMatrix = std::array<VoigtVector, 6>;
    using Tensor = LogarithmicStrainUtilities::Tensor;
    using GeometryType = ConstitutiveLaw::GeometryType;

    KRATOS_CLASS_POINTER_DEFINITION(UserMaterialLaw);

    /// External field given to the law in the integration point
    struct Field
    {
        std::string Name;                               /// Name in the library
        const Variable<double>* pVariable = nullptr;    /// Variable with the value, in the nodes or in the properties
        double Value = 0.0;                             /// Value if there is not any variable, or if nothing has it
    };

    /// Data of a call to the library
    struct StepData
    {
        // Input
        double Time = 0.0;                              /// At the end of the step
        double DeltaTime = 0.0;
        bool ComputeTangent = true;
        VoigtVector PreviousStrain{}, Strain{};         /// Small strain
        Tensor PreviousDeformationGradient, DeformationGradient;
        VoigtVector PreviousStress{};                   /// Cauchy in small strain, and second Piola-Kirchhoff in finite strain
        const std::vector<double>* pPreviousFields = nullptr;
        const std::vector<double>* pFields = nullptr;

        // Input at the start of the step, output at its end
        std::vector<double> State;
        double StoredEnergy = 0.0;
        double DissipatedEnergy = 0.0;

        // Output
        VoigtVector Stress{};
        VoigtMatrix Tangent{};                          /// Tangent[i][j] is the derivative of the stress i with respect to the strain j
        std::string Message;                            /// Reason of the failure
    };

    ///@}
    ///@name Operations
    ///@{

    typename ConstitutiveLaw::StressMeasure GetStressMeasure() override;

    typename ConstitutiveLaw::StrainMeasure GetStrainMeasure() override;

    void GetLawFeatures(typename ConstitutiveLaw::Features& rFeatures) override;

    void ResetMaterial(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues) override;

    void CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues) override;
    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    void FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override;

    bool Has(const Variable<bool>& rVariable) override;
    bool Has(const Variable<double>& rVariable) override;
    bool Has(const Variable<Vector>& rVariable) override;

    bool& GetValue(const Variable<bool>& rVariable, bool& rValue) override;
    double& GetValue(const Variable<double>& rVariable, double& rValue) override;
    Vector& GetValue(const Variable<Vector>& rVariable, Vector& rValue) override;

    void SetValue(
        const Variable<Vector>& rVariable,
        const Vector& rValue,
        const ProcessInfo& rCurrentProcessInfo) override;

    double& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<double>& rVariable,
        double& rValue) override;

    Vector& CalculateValue(
        ConstitutiveLaw::Parameters& rValues,
        const Variable<Vector>& rVariable,
        Vector& rValue) override;

    int Check(
        const Properties& rMaterialProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo) const override;

    ///@}

protected:
    ///@name Interface of the derived classes
    ///@{

    /// If the settings of the material have been given
    virtual bool IsConfigured() const { return false; }

    /// If the library receives the deformation gradient
    virtual bool IsFiniteStrain() const { return false; }

    /// State variables at the initial state
    virtual std::vector<double> GetInitialState() const { return {}; }

    /// Calls the library. Returns false if the library could not find the solution
    virtual bool Integrate(
        ConstitutiveLaw::Parameters& rValues,
        StepData& rData) const;

    /// Value of an internal variable with a state. Returns false if the law does not have it
    virtual bool GetStateVariable(
        const std::vector<double>& rState,
        const Variable<double>& rVariable,
        double& rValue) const { return false; }

    virtual bool GetStateVariable(
        const std::vector<double>& rState,
        const Variable<Vector>& rVariable,
        Vector& rValue) const { return false; }

    ///@}
    ///@name Tools for the derived classes
    ///@{

    /// Components that are not identically zero in the tangent. The normal stress of the plane stress laws is not one of them
    static const std::vector<std::size_t>& GetActiveComponents();

    /// Reads a field: the name of a variable, or a number
    static Field ReadField(
        const std::string& rName,
        const Kratos::Parameters Value);

    /// J F^-1 stress F^-T
    static VoigtVector PullBackStress(
        const VoigtVector& rCauchyStress,
        const Tensor& rDeformationGradient);

    /// 1/J F stress F^T
    static VoigtVector PushForwardStress(
        const VoigtVector& rPK2Stress,
        const Tensor& rDeformationGradient);

    static Tensor StressToTensor(const VoigtVector& rStress);

    static VoigtVector TensorToStress(const Tensor& rTensor);

    std::vector<Field> mFields;                         /// External fields, in the order of the library

    ///@}

private:
    ///@name Member Variables
    ///@{

    // History at the end of the last step
    VoigtVector mStrain{};
    VoigtVector mStress{};                              /// Cauchy in small strain, and second Piola-Kirchhoff in finite strain
    Tensor mDeformationGradient = IdentityMatrix(3);
    std::vector<double> mState;
    std::vector<double> mFieldValues;
    double mStoredEnergy = 0.0;
    double mDissipatedEnergy = 0.0;

    bool mIntegrationFailed = false;

    ///@}
    ///@name Private Operations
    ///@{

    /// Data of the step and call to the library
    StepData CalculateStep(
        ConstitutiveLaw::Parameters& rValues,
        const bool ComputeTangent,
        std::vector<double>& rFieldValues);

    /// Response with the stress measure that the element asks for
    void CalculateResponse(
        ConstitutiveLaw::Parameters& rValues,
        const bool IsSpatial,
        const bool DivideByJacobian);

    /// Elastic strain that produces the initial stress
    VoigtVector CalculateInitialElasticStrain(
        ConstitutiveLaw::Parameters& rValues,
        const VoigtVector& rInitialStress,
        const std::vector<double>& rFieldValues) const;

    std::vector<double> CalculateFields(
        const Properties& rMaterialProperties,
        const GeometryType& rGeometry,
        const Vector& rShapeFunctionsValues) const;

    static Tensor GetDeformationGradient3D(ConstitutiveLaw::Parameters& rValues);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    ///@}

}; // Class UserMaterialLaw

} // namespace Kratos
