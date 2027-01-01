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
#include <vector>

// Project includes
#include "includes/constitutive_law.h"
#include "includes/element.h"

namespace Kratos
{

/**
 * @class CohesiveInterfaceElement
 * @ingroup StructuralMechanicsApplication
 * @brief Interface between two sides, which can have zero thickness, for cohesive laws, joints and adhesives
 * @details The opening is the difference of the displacements of both sides in the axes of the middle surface. The strain vector of the law has it with this order: the sliding (one component in 2D and two in 3D),
 * and then the normal opening. The stress vector has the tractions in the same order. The interface laws of the PoromechanicsApplication and the cohesive laws of the ConstitutiveLawsApplication can be used.
 *
 * Nodes: first the ones of the lower side and then the ones of the upper side, in the same order, and the normal goes from the lower to the upper side. Only in the 2D4N the order is counterclockwise,
 * 1-2 in the lower side and 3-4 in the upper one, with 4 above 1, as in the other applications.
 *
 * The integration points are in the nodes, and also in the centre (8 nodes in each side) or in the centre and the edges (6 nodes): Gauss points give oscillations of the tractions with a stiff interface.
 *
 * With large rotations the axes are the ones of the deformed middle surface, and the forces are the derivative of the work of the tractions. So the sum of the moments is zero with any opening, and the tangent is symmetric if
 * the one of the law is symmetric. The tractions are forces by unit of initial area.
 *
 * Properties: CONSTITUTIVE_LAW and its parameters, and optionally THICKNESS in 2D. There is no mass.
 *
 * In the integration points: STRAIN (the opening), CAUCHY_STRESS_VECTOR (the tractions), LOCAL_AXIS_1, LOCAL_AXIS_2, LOCAL_AXIS_3 (the last one is the normal. In 2D, 1 and 2), INTEGRATION_COORDINATES, INTEGRATION_WEIGHT, and
 * the variables of the law.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CohesiveInterfaceElement
    : public Element
{
public:
    using BaseType = Element;

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(CohesiveInterfaceElement);

    CohesiveInterfaceElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties,
        const bool HasLargeRotations,
        const bool IsAxisymmetric);

    /// For the registration
    CohesiveInterfaceElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        const bool HasLargeRotations = false,
        const bool IsAxisymmetric = false);

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override;

    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rThisNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void ResetConstitutiveLaw() override;

    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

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

    void AddExplicitContribution(
        const VectorType& rRHSVector,
        const Variable<VectorType>& rRHSVariable,
        const Variable<array_1d<double, 3>>& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo) override;

    using BaseType::CalculateOnIntegrationPoints;

    void CalculateOnIntegrationPoints(const Variable<bool>& rVariable, std::vector<bool>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    using BaseType::SetValuesOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<double>& rVariable, const std::vector<double>& rValues, const ProcessInfo& rCurrentProcessInfo) override;
    void SetValuesOnIntegrationPoints(const Variable<Vector>& rVariable, const std::vector<Vector>& rValues, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    std::string Info() const override { return "CohesiveInterfaceElement #" + std::to_string(Id()); }

protected:
    CohesiveInterfaceElement() = default;

private:
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLaws;
    bool mHasLargeRotations = false;
    bool mIsAxisymmetric = false;

    /// An integration point of the middle surface
    struct IntegrationPointData
    {
        Vector ShapeFunctions; /// Of one side
        Matrix LocalGradients;
        double Weight;
    };

    /// Values of an integration point with the current displacements
    struct Kinematics;

    std::size_t GetDimension() const { return GetGeometry().size() == 4 || (GetGeometry().size() == 6 && GetGeometry().WorkingSpaceDimension() == 2) ? 2 : 3; }

    std::size_t GetNumberOfSideNodes() const { return GetGeometry().size() / 2; }

    /// Node of the upper side that corresponds to a node of the lower one
    std::size_t GetUpperNode(const std::size_t Index) const
    {
        return GetGeometry().size() == 4 ? 3 - Index : Index + GetNumberOfSideNodes();
    }

    const std::vector<IntegrationPointData>& GetPoints() const;

    void CalculateKinematics(Kinematics& rKinematics, const IntegrationPointData& rPoint, const bool ComputeSecondDerivatives) const;

    /// The material response. rVariables has the vectors that the parameters refer to
    template<class TFunction>
    void CallLaw(const std::size_t PointNumber, const ProcessInfo& rCurrentProcessInfo, Kinematics& rKinematics, const bool ComputeTangent, TFunction&& rFunction) const;

    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) const;

    void GetNodalVector(Vector& rValues, const Variable<array_1d<double, 3>>& rVariable, const int Step) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
