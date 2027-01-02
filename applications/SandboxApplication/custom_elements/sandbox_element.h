//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

#pragma once

// System includes
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// Project includes
#include "includes/constitutive_law.h"
#include "includes/element.h"
#include "custom_utilities/kernel_bundle.h"

namespace Kratos {

/**
 * @brief Backend-agnostic Kratos Element that evaluates cell integrals via a registered C kernel.
 *
 * The kernel bundle is resolved from KernelRegistry using SANDBOX_KERNEL_ID (or SANDBOX_KERNEL_KEY
 * on restart) stored on Properties or the element's DataValueContainer. No Python is called during
 * assembly, making CalculateLocalSystem fully OpenMP-safe and GIL-free.
 */
class KRATOS_API(SANDBOX_APPLICATION) SandboxElement : public Element {
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(SandboxElement);

    using BaseType = Element;

    struct ClGpCache {
        int stress_measure = 0;
        std::size_t dim = 0;
        double det_f = 1.0;
        Vector strain;
        Matrix def_grad;
        bool valid = false;
    };

    ///@}
    ///@name Life Cycle
    ///@{

    explicit SandboxElement(IndexType NewId = 0);

    SandboxElement(IndexType NewId, GeometryType::Pointer pGeometry);

    SandboxElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    SandboxElement(const SandboxElement& rOther);

    ~SandboxElement() override = default;

    ///@}
    ///@name Operators
    ///@{

    SandboxElement& operator=(const SandboxElement& rOther);

    ///@}
    ///@name Operations
    ///@{

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const override;

    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& ThisNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLumpedMassVector(
        VectorType& rLumpedMassVector,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    IntegrationMethod GetIntegrationMethod() const override;

    void Calculate(
        const Variable<double>& rVariable,
        double& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void Calculate(
        const Variable<array_1d<double, 3>>& rVariable,
        array_1d<double, 3>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void Calculate(
        const Variable<array_1d<double, 6>>& rVariable,
        array_1d<double, 6>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void Calculate(
        const Variable<Vector>& rVariable,
        Vector& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void Calculate(
        const Variable<Matrix>& rVariable,
        Matrix& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 3>>& rVariable,
        std::vector<array_1d<double, 3>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 4>>& rVariable,
        std::vector<array_1d<double, 4>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 6>>& rVariable,
        std::vector<array_1d<double, 6>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 9>>& rVariable,
        std::vector<array_1d<double, 9>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<Vector>& rVariable,
        std::vector<Vector>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<Matrix>& rVariable,
        std::vector<Matrix>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<ConstitutiveLaw::Pointer>& rVariable,
        std::vector<ConstitutiveLaw::Pointer>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateFirstDerivativesLHS(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateSensitivityMatrix(
        const Variable<double>& rDesignVariable,
        Matrix& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateSensitivityMatrix(
        const Variable<array_1d<double, 3>>& rDesignVariable,
        Matrix& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    /// Set per-element DOF orientation signs / local permutation for H(div), H(curl), and p>=3 spaces.
    void SetDofTransform(
        const std::vector<double>& rDofSigns,
        const std::vector<std::size_t>& rDofPerm = {},
        std::uint8_t CellPermutation = 0);

    const std::vector<double>& GetDofSigns() const { return mDofSigns; }
    const std::vector<std::size_t>& GetDofPerm() const { return mDofPerm; }
    std::uint8_t GetCellPermutation() const { return mCellPermutation; }

    /// Access Gauss-point history state buffers (committed and trial).
    const std::vector<double>& GetCommittedState() const { return mCommittedState; }
    const std::vector<double>& GetTrialState() const { return mTrialState; }
    void SetCommittedState(const std::vector<double>& rState);

    /// Override per-element reference quadrature rule (e.g. Cut-FEM sub-cell integration).
    void SetCustomQuadrature(
        const std::vector<double>& rQpts3D,
        const std::vector<double>& rQwts);
    void ClearCustomQuadrature();
    bool HasCustomQuadrature() const { return mUseCustomQuadrature; }

    /// Number of cloned ConstitutiveLaw instances attached to this element.
    std::size_t GetNumberOfConstitutiveLaws() const { return mConstitutiveLawVector.size(); }

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override;

    ///@}

private:
    ///@name Member Variables
    ///@{

    mutable std::shared_ptr<const SandboxKernelBundle> mpBundle;
    mutable int mCachedKernelId = -1;
    std::string mSavedKernelKey;

    /// Per-element DOF orientation signs (+1 / -1) and optional local permutation (H(div), H(curl), p>=3).
    std::vector<double> mDofSigns;
    std::vector<std::size_t> mDofPerm;
    std::uint8_t mCellPermutation = 0;

    /// Per-element Gauss-point history state buffers and optional Kratos ConstitutiveLaws.
    mutable std::vector<double> mTrialState;
    std::vector<double> mCommittedState;
    mutable std::vector<ConstitutiveLaw::Pointer> mConstitutiveLawVector;
    mutable std::vector<ClGpCache> mLastClCache;

    /// Optional per-element Cut-FEM reference quadrature override.
    bool mUseCustomQuadrature = false;
    std::vector<double> mCustomQpts;
    std::vector<double> mCustomQwts;

    ///@}
    ///@name Private Operations
    ///@{

    const SandboxKernelBundle& ResolveBundle() const;

    void EnsureConstitutiveLawsInitialized(const SandboxKernelBundle& rBundle) const;

    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool ComputeLHS,
        bool ComputeRHS) const;

    void CalculateCellMatrixKernel(
        const SandboxKernelBundle& rBundle,
        SandboxTabulateTensorFloat64 pKernel,
        const SandboxKernelInputSpec& rSpec,
        MatrixType& rOutMatrix,
        const ProcessInfo& rCurrentProcessInfo) const;

    void FillDerivativeVector(Vector& rValues, int Step, int Order) const;

    bool EvaluatePostprocessKernel(
        const std::string& rVarName,
        const ProcessInfo& rCurrentProcessInfo,
        std::vector<double>& rFlatOut,
        const SandboxPostprocessEntry*& rpEntry) const;

    void EvaluateSensitivityKernel(
        const std::string& rDesignVarName,
        Matrix& rOutput,
        const ProcessInfo& rCurrentProcessInfo) const;

    template <std::size_t TSize>
    void CalculateArrayOnIntegrationPoints(
        const Variable<array_1d<double, TSize>>& rVariable,
        std::vector<array_1d<double, TSize>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) const;

    template <std::size_t TSize>
    void CalculateArrayElemental(
        const Variable<array_1d<double, TSize>>& rVariable,
        array_1d<double, TSize>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) const;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;

    ///@}
};

} // namespace Kratos
