// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Ignasi de Pouplana,
//                   Vahid Galavi
//

#pragma once

// Project includes
#include "containers/array_1d.h"
#include "custom_retention/retention_law.h"
#include "geometries/geometry.h"
#include "includes/constitutive_law.h"
#include "includes/define.h"
#include "includes/element.h"

// Application includes
#include "integration_coefficients_calculator.hpp"
#include "stress_state_policy.h"

namespace Kratos
{

class Serializer;

class KRATOS_API(GEO_MECHANICS_APPLICATION) UPwBaseElement : public Element
{
public:
    using SizeType = std::size_t;

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(UPwBaseElement);

    using Element::Element;

    /// Constructor using an array of nodes
    UPwBaseElement(IndexType                                       NewId,
                   const NodesArrayType&                           ThisNodes,
                   std::unique_ptr<StressStatePolicy>              pStressStatePolicy,
                   std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier = nullptr);

    UPwBaseElement(IndexType                                       NewId,
                   GeometryType::Pointer                           pGeometry,
                   std::unique_ptr<StressStatePolicy>              pStressStatePolicy,
                   std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier = nullptr);

    UPwBaseElement(IndexType                                       NewId,
                   GeometryType::Pointer                           pGeometry,
                   PropertiesType::Pointer                         pProperties,
                   std::unique_ptr<StressStatePolicy>              pStressStatePolicy,
                   std::unique_ptr<IntegrationCoefficientModifier> pCoefficientModifier = nullptr);

    ~UPwBaseElement() override                           = default;
    UPwBaseElement(const UPwBaseElement&)                = delete;
    UPwBaseElement& operator=(const UPwBaseElement&)     = delete;
    UPwBaseElement(UPwBaseElement&&) noexcept            = delete;
    UPwBaseElement& operator=(UPwBaseElement&&) noexcept = delete;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    /// Keeps the temperatures of the beginning of the stage, where the thermal strains are zero
    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo&) const override;

    void ResetConstitutiveLaw() override;

    GeometryData::IntegrationMethod GetIntegrationMethod() const override;

    void CalculateLocalSystem(MatrixType&        rLeftHandSideMatrix,
                              VectorType&        rRightHandSideVector,
                              const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo&) const override;

    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void GetValuesVector(Vector& rValues, int Step) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step) const override;

    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable,
                                      std::vector<ConstitutiveLaw::Pointer>&    rValues,
                                      const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable,
                                      std::vector<array_1d<double, 3>>&    rValues,
                                      const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<Matrix>& rVariable,
                                      std::vector<Matrix>&    rValues,
                                      const ProcessInfo&      rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<double>& rVariable,
                                      std::vector<double>&    rValues,
                                      const ProcessInfo&      rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      std::vector<Vector>&    rValues,
                                      const ProcessInfo&      rCurrentProcessInfo) override;

    using Element::CalculateOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<double>&    rVariable,
                                      const std::vector<double>& rValues,
                                      const ProcessInfo&         rCurrentProcessInfo) override;

    void SetValuesOnIntegrationPoints(const Variable<Vector>&    rVariable,
                                      const std::vector<Vector>& rValues,
                                      const ProcessInfo&         rCurrentProcessInfo) override;

    void SetValuesOnIntegrationPoints(const Variable<Matrix>&    rVariable,
                                      const std::vector<Matrix>& rValues,
                                      const ProcessInfo&         rCurrentProcessInfo) override;

    using Element::SetValuesOnIntegrationPoints;

    /// An element with the same scalar functions as the water pressure, for the energy balance
    Element::Pointer CreateThermalElement(IndexType NewId) const;

    /// Derivatives of the residual of this element with respect to the nodal temperatures, with opposite sign. The one of the viscosity is not included
    void CalculateThermalCouplingMatrix(Matrix& rMatrix, const ProcessInfo& rCurrentProcessInfo);

    std::string Info() const override;

    void PrintInfo(std::ostream& rOStream) const override;

protected:
    GeometryData::IntegrationMethod mThisIntegrationMethod;

    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLawVector;
    std::vector<RetentionLaw::Pointer>    mRetentionLawVector;

    std::vector<Vector> mStressVector;
    std::vector<Vector> mStateVariablesFinalized;

    virtual void CalculateMaterialStiffnessMatrix(MatrixType& rStiffnessMatrix, const ProcessInfo& CurrentProcessInfo);

    virtual void CalculateAll(MatrixType&        rLeftHandSideMatrix,
                              VectorType&        rRightHandSideVector,
                              const ProcessInfo& CurrentProcessInfo,
                              bool               CalculateStiffnessMatrixFlag,
                              bool               CalculateResidualVectorFlag);

    std::vector<double> CalculateIntegrationCoefficients(const GeometryType::IntegrationPointsArrayType& rIntegrationPoints,
                                                         const Vector& rDetJs) const;

    void CalculateDerivativesOnInitialConfiguration(double&      rDetJ,
                                                    Matrix&      rJ0,
                                                    Matrix&      rInvJ0,
                                                    Matrix&      rDNu_DX0,
                                                    unsigned int IntegrationPointIndex) const;

    void CalculateJacobianOnCurrentConfiguration(double& detJ, Matrix& rJ, Matrix& rInvJ, unsigned int GPoint) const;

    virtual std::size_t GetNumberOfDOF() const;

    /// The geometry with the functions of the water pressure and the temperature
    virtual const GeometryType& GetScalarGeometry() const { return GetGeometry(); }

    /// The constitutive matrix of each integration point. Only the elements that have it can be coupled with the temperature
    virtual std::vector<Matrix> CalculateConstitutiveMatrices(const ProcessInfo& rCurrentProcessInfo) { return {}; }

    virtual bool SupportsThermalCoupling() const { return false; }

    /// If some property depends on the temperature, and the nodes have it
    bool HasThermalCoupling() const;

    /// Takes the thermal strain from a strain vector: the law only receives the rest
    void SubtractThermalStrain(Vector& rStrainVector, IndexType IntegrationPoint) const;

    /// DYNAMIC_VISCOSITY divided by the one of the table of the properties for the present temperature, if there is any
    void MultiplyByFluidityFactors(std::vector<double>& rRelativePermeabilities) const;

    /// Voigt vector of the identity. With BIOT_COEFFICIENT_VECTOR it has the ratio of each component and the mean one
    Vector GetCouplingVector() const;

    StressStatePolicy& GetStressStatePolicy() const;

    std::unique_ptr<IntegrationCoefficientModifier> CloneIntegrationCoefficientModifier() const;

private:
    [[nodiscard]] virtual DofsVectorType GetDofs() const;

    std::vector<double> CalculateScalarValues(const Variable<double>& rVariable, IndexType Step = 0) const;

    /// Volume of water that each integration point loses by unit of temperature, with the weight of the point
    std::vector<double> CalculateThermalMassCoefficients(const ProcessInfo& rCurrentProcessInfo);

    void AddThermalFlow(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo);

    friend Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    std::unique_ptr<StressStatePolicy> mpStressStatePolicy;
    IntegrationCoefficientsCalculator  mIntegrationCoefficientsCalculator;
    std::vector<double>                mReferenceTemperatures; /// Of the integration points
};

// Class UPwBaseElement

} // namespace Kratos
