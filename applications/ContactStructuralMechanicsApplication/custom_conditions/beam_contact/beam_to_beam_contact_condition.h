// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Antigravity
//

#pragma once

// System includes
#include <array>

// External includes

// Project includes
#include "includes/condition.h"
#include "includes/serializer.h"
#include "custom_utilities/beam_contact/beam_contact_kinematics.h"

namespace Kratos
{

/**
 * @class BeamToBeamContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Frictionless penalty contact condition between two 3D 2-node beam segments (AB and CD).
 *
 * Uses a flat 4-node geometry [A, B, C, D] and DISPLACEMENT DOFs only (12 DOFs, no ROTATION).
 * Supports point-to-point (bilateral), line-to-line (GPTS), endpoint, and force-level ABC blend.
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) BeamToBeamContactCondition
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BeamToBeamContactCondition);

    using BaseType = Condition;
    using IndexType = std::size_t;
    using SizeType = std::size_t;
    using NodeType = Node;
    using GeometryType = Geometry<NodeType>;
    using NodesArrayType = GeometryType::PointsArrayType;
    using PropertiesType = Properties;
    using VectorType = Vector;
    using MatrixType = Matrix;
    using EquationIdVectorType = Condition::EquationIdVectorType;
    using DofsVectorType = Condition::DofsVectorType;

    static constexpr SizeType kNumNodes = 4;
    static constexpr SizeType kDim = 3;
    static constexpr SizeType kMatrixSize = kNumNodes * kDim; // 12

    enum class Formulation : int {
        PointOnly = 0,
        LineOnly = 1,
        Endpoint = 2,
        ABC = 3
    };

    /// Default constructor (for serialization)
    BeamToBeamContactCondition() = default;

    /// Constructor with geometry pointer
    BeamToBeamContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry);

    /// Constructor with geometry and properties pointers
    BeamToBeamContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    /// Copy constructor
    BeamToBeamContactCondition(const BeamToBeamContactCondition& rOther) = default;

    /// Destructor
    ~BeamToBeamContactCondition() override = default;

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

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

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    /// Computes contact potential energy Pi(g) for the current configuration (useful for dynamic energy checks).
    double CalculateContactPotential(const ProcessInfo& rCurrentProcessInfo) const;

    // Configuration setters/getters
    void SetFormulation(const Formulation NewFormulation) { mFormulation = NewFormulation; }
    Formulation GetFormulation() const { return mFormulation; }

    void SetRadii(const double Radius1, const double Radius2)
    {
        mRadius1 = Radius1;
        mRadius2 = Radius2;
        mHasExplicitRadii = true;
    }

    void SetPenaltyPoint(const double PenaltyPoint)
    {
        mPenaltyPoint = PenaltyPoint;
        mHasExplicitPenaltyPoint = true;
    }

    void SetPenaltyLine(const double PenaltyLine)
    {
        mPenaltyLine = PenaltyLine;
        mHasExplicitPenaltyLine = true;
    }

    void SetRegularizationGap(const double RegularizationGap)
    {
        mRegularizationGap = RegularizationGap;
        mHasExplicitRegularizationGap = true;
    }

    void SetParallelTolerance(const double ParallelTol) { mParallelTol = ParallelTol; }

    std::string Info() const override
    {
        return "BeamToBeamContactCondition";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info() << " #" << Id();
    }

private:
    Formulation mFormulation = Formulation::PointOnly;
    double mRadius1 = 0.0;
    double mRadius2 = 0.0;
    bool mHasExplicitRadii = false;

    double mPenaltyPoint = 0.0;
    bool mHasExplicitPenaltyPoint = false;

    double mPenaltyLine = 0.0;
    bool mHasExplicitPenaltyLine = false;

    double mRegularizationGap = 0.0;
    bool mHasExplicitRegularizationGap = false;

    double mParallelTol = 1.0e-12;

    void ResolveRadii(double& rR1, double& rR2) const;
    double ResolvePenaltyPoint() const;
    double ResolveRegularizationGap(const double R1, const double R2) const;

    void GetCurrentNodalPositions(std::array<BeamContactKinematics::Vec3, kNumNodes>& rX) const;

    void CalculateConditionSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool ComputeLHS,
        const bool ComputeRHS) const;

    void AddPointContactContribution(
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rX,
        const double R1,
        const double R2,
        const double PenaltyPoint,
        const double RegularizationGap,
        const double Weight,
        BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
        array_1d<double, kMatrixSize>& rRHS,
        const bool ComputeLHS,
        const bool ComputeRHS) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
