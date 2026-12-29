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

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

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

    ///@}
    ///@name Private Operations
    ///@{

    const SandboxKernelBundle& ResolveBundle() const;

    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        bool ComputeLHS,
        bool ComputeRHS) const;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;

    ///@}
};

} // namespace Kratos
