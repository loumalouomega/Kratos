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
#include "includes/condition.h"

// Application includes
#include "custom_utilities/free_field_motion.h"

namespace Kratos
{

/**
 * @class AbsorbingBoundaryCondition
 * @ingroup StructuralMechanicsApplication
 * @brief Boundary of a soil or a rock that absorbs the waves that go out, and lets the ones of an earthquake come in
 * @details With the outward normal n and the motion of the ground without the structure, u_0, the traction is
 *
 *     t = s(u_0) . n + C ( u_0' - u' ) + K ( u_0 - u + u_s ) + t_s,      C = rho V_p n n + rho V_s (I - n n),      K = ( (lambda + 2 mu) n n + mu (I - n n) ) / L
 *
 * In a horizontal base s(u_0) . n + C u_0' is 2 rho V v for the waves that go up, with their velocity v, and zero for the ones that go down. In the lateral sides the traction is the one of the soil without structure.
 * So the same condition is a compliant base and a free-field side.
 *
 * - The material is the one of the properties (ElasticWaveMedium), which are usually the ones of the neighbour element. In 2D, THICKNESS is used if it is defined.
 * - L is ABSORBING_BOUNDARY_THICKNESS of the condition or of the properties, the size of the soil out of the model. Without it there are no springs, and the model does not have supports for the static loads.
 * - u_s and t_s are the displacement and the reactions of a previous static analysis with fixed supports (AbsorbingBoundaryUtility::ReleaseSupports).
 *
 * The damping matrix is for the implicit schemes. In the explicit ones the force is the one of the last known velocity: with central differences it is half a step late, and the
 * reflection is w dt / 4. So the time step must be small for the period of the waves.
 *
 * Reference: J. Lysmer, R.L. Kuhlemeyer, Finite dynamic model for infinite media, J. Eng. Mech. Div. ASCE 95(4), 1969.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) AbsorbingBoundaryCondition
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(AbsorbingBoundaryCondition);

    using Array3 = array_1d<double, 3>;

    AbsorbingBoundaryCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry)
        : Condition(NewId, pGeometry) {}

    AbsorbingBoundaryCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties)
        : Condition(NewId, pGeometry, pProperties) {}

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<AbsorbingBoundaryCondition>(NewId, GetGeometry().Create(rThisNodes), pProperties);
    }

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<AbsorbingBoundaryCondition>(NewId, pGeometry, pProperties);
    }

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rConditionDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(
        Vector& rValues,
        int Step = 0) const override;

    void GetFirstDerivativesVector(
        Vector& rValues,
        int Step = 0) const override;

    void GetSecondDerivativesVector(
        Vector& rValues,
        int Step = 0) const override;

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// The force of the dampers is not here, because the schemes add it
    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void AddExplicitContribution(
        const VectorType& rRHS,
        const Variable<VectorType>& rRHSVariable,
        const Variable<Array3>& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// Calculates the forces of the motion of the ground without the structure
    void SetFreeField(
        const FreeFieldMotion& rMotion,
        const double Time);

    /// The displacement and the forces in the nodes of the static state
    void SetStaticState(
        const Vector& rDisplacements,
        const Vector& rForces);

    /// If the normal of the geometry goes to the inside
    void SetNormalIsInward(const bool NormalIsInward) { mNormalSign = NormalIsInward ? -1.0 : 1.0; }

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "AbsorbingBoundaryCondition #" + std::to_string(Id()); }

private:
    double mNormalSign = 1.0;
    Vector mFreeFieldForces;       /// In the nodes. Empty without motion, like the other ones
    Vector mStaticDisplacements;
    Vector mStaticForces;

    double GetSpringThickness() const;

    void GetNodalVector(
        const Variable<Array3>& rVariable,
        Vector& rValues,
        const int Step) const;

    /// The integral of N^T (NormalValue n n + TangentValue (I - n n)) N
    void CalculateBoundaryMatrix(
        Matrix& rMatrix,
        const double NormalValue,
        const double TangentValue) const;

    /// Calls rFunction(coordinates, outward normal, weight, N) in each integration point of the initial geometry
    template<class TFunction>
    void ForEachPoint(TFunction&& rFunction) const;

    friend class Serializer;

    AbsorbingBoundaryCondition() = default;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
