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

// System includes
#include <array>
#include <vector>

// Project includes
#include "includes/constitutive_law.h"
#include "includes/element.h"

namespace Kratos
{

/**
 * @class UnbondedTendonElement
 * @ingroup StructuralMechanicsApplication
 * @brief Tendon that slides with friction inside of a sheath
 * @details The displacement u of the sheath is DISPLACEMENT, which the nodes share with the concrete (see EmbeddedEntityUtility). TENDON_SLIP (g) is the slip of the tendon along the sheath, in the direction from
 * the first to the second node. The strain of the tendon is
 *
 *     e = t . du/ds + dg/ds
 *
 * and the friction q, a force per unit length, has the threshold of the formulas of losses, where N is the force of the tendon and dt/ds the curvature:
 *
 *     |q| <= mu (|dt/ds| + k) N
 *
 * With FRICTION_COEFFICIENT = 0 the tendon is free. The fixed tendon (bonded) has g = 0 in all the nodes.
 *
 * u is quadratic, and g is linear in each half of the element. The strain is constant in each half (the average), and the friction is in the nodes. So each node only has to compare the friction with the difference of the forces of its two sides,
 * as in the differential equation. A quadratic slip with Gauss points, or with a multiplier, gives iterations that alternate between two states when the sliding changes its direction.
 *
 * The sticking has a stiffness, TENDON_SHEATH_STIFFNESS, by unit of length. The default value, 10 E A / h^2 where h is the length of each half, gives a slip that is small in comparison with the elongation. The matrix does not have the
 * change of the threshold with N, so it is symmetric, and the error of the iterations decreases by mu theta. Without a line search, with a small minimum
 * coefficient, the iterations can diverge when the direction of the sliding changes, or with jacks in both ends. See the settings in prestressing_tendon_process.py.
 *
 * The force of the jacks is TENDON_END_FORCES of the element: two forces in the direction that pulls out the ends, where the positive values are tensions. They act on the tendon and, with the opposite direction, on the sheath. After the
 * jacking, a fixed TENDON_SLIP in the end is the anchorage.
 *
 * The elements should follow the curve with the middle node too. Small displacements. There is no mass.
 *
 * Properties: CONSTITUTIVE_LAW (uniaxial), CROSS_AREA, FRICTION_COEFFICIENT (mu) and TENDON_WOBBLE_COEFFICIENT (k).
 *
 * In the integration points, the centres of the two halves: AXIAL_FORCE, TENDON_SLIP, TENDON_INTERFACE_FORCE, STRAIN, PK2_STRESS_VECTOR, INTEGRATION_COORDINATES, and the variables of the law.
 *
 * Reference: EN 1992-1-1:2004, 5.10.5.
 */
template<std::size_t TDimension>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) UnbondedTendonElement
    : public Element
{
public:
    using BaseType = Element;

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(UnbondedTendonElement);

    static constexpr std::size_t NumberOfNodes = 3;
    static constexpr std::size_t BlockSize = TDimension + 1;
    static constexpr std::size_t SystemSize = NumberOfNodes * BlockSize;
    static constexpr std::size_t NumberOfPoints = 2;

    UnbondedTendonElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry) : BaseType(NewId, pGeometry) {}

    UnbondedTendonElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) : BaseType(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<UnbondedTendonElement>(NewId, GetGeometry().Create(rThisNodes), pProperties);
    }

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<UnbondedTendonElement>(NewId, pGeometry, pProperties);
    }

    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rThisNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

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

    using BaseType::CalculateOnIntegrationPoints;

    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    std::string Info() const override { return "UnbondedTendonElement #" + std::to_string(Id()); }

protected:
    UnbondedTendonElement() = default;

private:
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLaws;
    std::array<double, 2 * NumberOfPoints> mFrictionSlip{}; /// Permanent slip in the two nodes of each half, at the end of the last step

    /// Values of a half of the element
    struct PointResponse;

    void CalculatePoint(
        PointResponse& rPoint,
        const std::size_t PointNumber,
        const ProcessInfo& rCurrentProcessInfo) const;

    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
