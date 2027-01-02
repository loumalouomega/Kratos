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

// Project includes
#include "includes/element.h"

// Application includes
#include "custom_constitutive/discrete_element_law.h"

namespace Kratos
{

/**
 * @class DiscreteElement
 * @ingroup StructuralMechanicsApplication
 * @brief Connection between two nodes, or between a node and the ground, with a law of the relative displacements and rotations: bearings, isolators, stops, dampers, soil springs, hinges
 * @details The connection is in a point P. Each node i moves it as a rigid arm e_i, and the relative motion is, in the local axes Q:
 *
 *     d = Q^T [u_2 + t_2 x e_2 - u_1 - t_1 x e_1,   t_2 - t_1],        F = law(d, v),        v = dd/dt
 *
 * With one node the ground is the first one, so d is the motion of the node. The forces are in equilibrium, and a rigid motion does not give any force.
 *
 * - RIGID_OFFSET_FIRST_NODE and RIGID_OFFSET_SECOND_NODE (global axes) are the arms. If none is given, P is in the middle of the two nodes. With one node, the arm is RIGID_OFFSET_FIRST_NODE.
 * - LOCAL_AXIS_1 and LOCAL_AXIS_2 give Q. By default the first axis goes from the first node to the second one, and if they are in the same place, or there is only one, the local axes are the global ones.
 * - CONSTITUTIVE_LAW (optional): a DiscreteElementLaw, or any law with 6 strains.
 * - DISCRETE_STIFFNESS_MATRIX and DISCRETE_DAMPING_MATRIX (optional), in local axes. With size 6 they act on d and v, and with the number of degrees of freedom of the element, on the motion of its nodes, without the arms.
 * - DISCRETE_MASS_MATRIX (optional), in local axes, with the size of the element.
 *
 * All these data can be in the element or in its properties. The nodes can be without rotations, if the connection does not have arms, and then the matrices of the element have half of the size.
 *
 * With LargeRotation = true ("LargeRotationDiscreteElement3D2N") the rotations are finite: the arms turn with their nodes and the axes with the first one (they are fixed with one node), and the relative rotation is the rotation vector
 * of R_1^T R_2. As in the corotational beams, the increments of ROTATION are turns around the global axes, and the moments too.
 *
 * In dynamics the element gives the force without the part C v, C = dF/dv, because the schemes add it. Without velocities in the nodes (static analyses) they are the increments of the step divided by the time step.
 *
 * Results: FORCE and MOMENT, RELATIVE_DISPLACEMENT and RELATIVE_ROTATION, in local axes, and the ones of the law.
 */
template<std::size_t TNumNodes, bool LargeRotation>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) DiscreteElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(DiscreteElement);

    static constexpr std::size_t MaximumSize = 6 * TNumNodes;

    using LawResponse = DiscreteElementLaw::Response;

    DiscreteElement() = default;

    DiscreteElement(IndexType NewId, GeometryType::Pointer pGeometry) : Element(NewId, pGeometry) {}

    DiscreteElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Clone(IndexType NewId, NodesArrayType const& rThisNodes) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    IntegrationMethod GetIntegrationMethod() const override { return GeometryData::IntegrationMethod::GI_GAUSS_1; }

    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "DiscreteElement #" + std::to_string(Id()); }

private:
    /// Relative motion and its derivatives with respect to (displacement, rotation) of each node
    struct Kinematics
    {
        array_1d<double, 6> Strain;
        BoundedMatrix<double, 6, MaximumSize> B;
        std::array<BoundedMatrix<double, MaximumSize, MaximumSize>, 6> SecondDerivatives; /// Only with large rotations
    };

    ConstitutiveLaw::Pointer mpLaw = nullptr;
    std::array<std::array<double, 4>, TNumNodes> mQuaternions{};            /// Rotation of the nodes at the end of the last step: w, x, y, z
    std::array<array_1d<double, 3>, TNumNodes> mRotationVectors{};          /// ROTATION at the end of the last step

    bool HasRotations() const { return GetGeometry()[0].HasDofFor(ROTATION_X); }

    /// Number of degrees of freedom
    std::size_t GetSize() const { return (HasRotations() ? 6 : 3) * TNumNodes; }

    /// Of the element or of the properties
    template<class TVariable>
    bool HasParameter(const TVariable& rVariable) const { return this->Has(rVariable) || GetProperties().Has(rVariable); }

    template<class TVariable>
    const typename TVariable::Type& GetParameter(const TVariable& rVariable) const { return this->Has(rVariable) ? this->GetValue(rVariable) : GetProperties()[rVariable]; }

    /// The columns are the local axes
    BoundedMatrix<double, 3, 3> GetLocalAxes() const;

    std::array<array_1d<double, 3>, TNumNodes> GetArms() const;

    std::array<double, 4> GetQuaternion(const IndexType Node) const;

    void CalculateKinematics(Kinematics& rKinematics) const;

    /// Law and matrices of size 6. Returns the relative velocity
    array_1d<double, 6> CalculateLaw(const Kinematics& rKinematics, LawResponse& rResponse, const ProcessInfo& rCurrentProcessInfo, const bool Finalize);

    /// T^T A T for a matrix of the element in local axes
    BoundedMatrix<double, MaximumSize, MaximumSize> RotateMatrix(const Matrix& rMatrix) const;

    bool IsNodalMatrix(const Variable<Matrix>& rVariable) const { return HasParameter(rVariable) && GetParameter(rVariable).size1() != 6; }

    /// From the complete matrix or vector to the one of the degrees of freedom of the nodes
    IndexType GetIndex(const IndexType Dof) const { return HasRotations() ? Dof : 6 * (Dof / 3) + Dof % 3; }

    void GetNodalVector(const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, Vector& rValues, const int Step) const;

    void CalculateAll(MatrixType* pLeftHandSide, VectorType* pRightHandSide, const ProcessInfo& rCurrentProcessInfo);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
