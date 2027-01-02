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
#include <memory>
#include <string>

// Project includes
#include "includes/condition.h"
#include "includes/element.h"
#include "custom_utilities/kernel_bundle.h"

namespace Kratos {

/**
 * @brief Backend-agnostic Kratos Condition that evaluates exterior facet (ds) integrals.
 *
 * Because UFCx exterior_facet kernels integrate on a facet of a parent cell (needing the
 * parent cell's coordinate_dofs, coefficients, and local facet index), SandboxCondition
 * holds a weak reference to its parent Element along with the Basix local facet index
 * and optional subdomain tag (for ds(tag)).
 */
class KRATOS_API(SANDBOX_APPLICATION) SandboxCondition : public Condition {
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(SandboxCondition);

    using BaseType = Condition;

    ///@}
    ///@name Life Cycle
    ///@{

    explicit SandboxCondition(IndexType NewId = 0);

    SandboxCondition(IndexType NewId, GeometryType::Pointer pGeometry);

    SandboxCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    SandboxCondition(const SandboxCondition& rOther);

    ~SandboxCondition() override = default;

    ///@}
    ///@name Operators
    ///@{

    SandboxCondition& operator=(const SandboxCondition& rOther);

    ///@}
    ///@name Operations
    ///@{

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& ThisNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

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

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rConditionDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    /// Link this boundary condition to its parent cell, Basix local facet index, and ds subdomain tag.
    void SetParentElement(
        Element::Pointer pParentElement,
        int LocalFacetIndex,
        int SubdomainId = -1);

    /// Link this condition as an interior facet (dS) pairing cell+ and cell- with Basix facet orientations.
    void SetInteriorFacetParents(
        Element::Pointer pParentPlus,
        int LocalFacetPlus,
        Element::Pointer pParentMinus,
        int LocalFacetMinus,
        std::uint8_t QuadPermPlus = 0,
        std::uint8_t QuadPermMinus = 0,
        int SubdomainId = -1);

    /// Link this condition as an immersed (Cut-FEM) boundary segment inside a cut parent element.
    void SetImmersedBoundaryQuadrature(
        Element::Pointer pParentElement,
        const std::vector<double>& rQptsRef3D,
        const std::vector<double>& rPhysicalQwts,
        const std::vector<double>& rNormals3D,
        int SubdomainId = -1);

    /// Link this condition as a non-matching Mortar/Nitsche interface pairing two arbitrary parent cells.
    void SetNonMatchingInterfaceParents(
        Element::Pointer pParentPlus,
        Element::Pointer pParentMinus,
        const std::vector<double>& rQptsPlusRef3D,
        const std::vector<double>& rQptsMinusRef3D,
        const std::vector<double>& rPhysicalQwts,
        const std::vector<double>& rNormals3D,
        int SubdomainId = -1);

    bool IsInteriorFacet() const { return mpParentElementMinus != nullptr; }
    bool HasCustomQuadrature() const { return mUseCustomQuadrature; }
    int GetLocalFacetIndex() const { return mLocalFacetIndex; }
    int GetLocalFacetIndexMinus() const { return mLocalFacetIndexMinus; }
    int GetSubdomainId() const { return mSubdomainId; }
    Element::Pointer pGetParentElement() const;
    Element::Pointer pGetParentElementMinus() const { return mpParentElementMinus; }

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override;

    ///@}

private:
    ///@name Member Variables
    ///@{

    Element::Pointer mpParentElement = nullptr;
    int mLocalFacetIndex = -1;
    Element::Pointer mpParentElementMinus = nullptr;
    int mLocalFacetIndexMinus = -1;
    std::uint8_t mQuadPermPlus = 0;
    std::uint8_t mQuadPermMinus = 0;
    int mSubdomainId = -1;
    bool mUseCustomQuadrature = false;
    std::vector<double> mCustomQptsPlus;
    std::vector<double> mCustomQptsMinus;
    std::vector<double> mCustomQwts;
    std::vector<double> mCustomNormals;
    mutable std::shared_ptr<const SandboxKernelBundle> mpBundle;
    mutable int mCachedKernelId = -1;
    std::string mSavedKernelKey;

    ///@}
    ///@name Private Operations
    ///@{

    const SandboxKernelBundle& ResolveBundle() const;

    const SandboxFacetKernelPair* FindFacetKernels(const SandboxKernelBundle& rBundle) const;

    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool ComputeLHS,
        bool ComputeRHS) const;

    void CalculateInteriorFacetAll(
        const SandboxKernelBundle& rBundle,
        const SandboxFacetKernelPair& rPair,
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool ComputeLHS,
        bool ComputeRHS) const;

    void CalculateFacetMatrixKernel(
        bool IsMass,
        MatrixType& rOutMatrix,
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
