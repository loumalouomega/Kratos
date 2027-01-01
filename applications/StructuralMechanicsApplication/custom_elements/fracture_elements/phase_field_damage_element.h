//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once

// Project includes
#include "includes/element.h"

namespace Kratos
{

/**
 * @class PhaseFieldDamageElement
 * @ingroup StructuralMechanicsApplication
 * @brief The equation of the phase field of fracture
 * @details With the functions of PhaseFieldModel,
 *
 *     g'(d) H + (G_c / c_0) ( a'(d) / l - 2 l lap d ) + eta (d - d_old) / dt = 0
 *
 * H is the driving energy of each integration point, CRACK_DRIVING_ENERGY, which PhaseFieldUtility takes from the laws of the elements of the solid. eta is the optional PHASE_FIELD_VISCOSITY.
 * The same class works with all the geometries, and the integration points are the ones of the elements of the solid (INTEGRATION_ORDER in the properties).
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) PhaseFieldDamageElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(PhaseFieldDamageElement);

    PhaseFieldDamageElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry)
        : Element(NewId, pGeometry) {}

    PhaseFieldDamageElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties)
        : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<PhaseFieldDamageElement>(NewId, GetGeometry().Create(rThisNodes), pProperties);
    }

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<PhaseFieldDamageElement>(NewId, pGeometry, pProperties);
    }

    IntegrationMethod GetIntegrationMethod() const override { return mIntegrationMethod; }

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(
        Vector& rValues,
        int Step = 0) const override;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
    }

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
    }

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
    }

    /// CRACK_DRIVING_ENERGY
    void SetValuesOnIntegrationPoints(
        const Variable<double>& rVariable,
        const std::vector<double>& rValues,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// CRACK_DRIVING_ENERGY, CRACK_PHASE_FIELD, CRACK_SURFACE_ENERGY (by unit of volume) and INTEGRATION_WEIGHT
    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "PhaseFieldDamageElement #" + std::to_string(Id()); }

private:
    IntegrationMethod mIntegrationMethod = IntegrationMethod::GI_GAUSS_1;
    Vector mDrivingEnergy; /// In each integration point

    void CalculateAll(
        Matrix* pLeftHandSide,
        Vector* pRightHandSide,
        const ProcessInfo& rCurrentProcessInfo) const;

    /// Calls rFunction(point, weight, N, DN_DX) in each integration point
    template<class TFunction>
    void ForEachPoint(TFunction&& rFunction) const;

    friend class Serializer;

    PhaseFieldDamageElement() = default;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class PhaseFieldDamageElement

} // namespace Kratos
