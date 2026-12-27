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
 * @class BeamToSurfaceContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Frictionless GPTS closest-point penalty contact condition between a 3D 2-node beam
 *        segment [A, B] and a 3D solid boundary facet (Triangle3D3 or Quadrilateral3D4).
 *
 * Uses a flat (2 + TNumFacetNodes)-node geometry [A, B, S_0, ..., S_{m-1}] and
 * DISPLACEMENT DOFs only (no ROTATION). Supports face, edge, and vertex closest-point
 * projections with exact unsymmetric linearization.
 */
template<std::size_t TNumFacetNodes>
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) BeamToSurfaceContactCondition
    : public Condition
{
    static_assert(TNumFacetNodes == 3 || TNumFacetNodes == 4,
                  "BeamToSurfaceContactCondition only supports Triangle3D3 (3) and Quadrilateral3D4 (4).");

public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BeamToSurfaceContactCondition);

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

    static constexpr SizeType kNumBeamNodes = 2;
    static constexpr SizeType kNumFacetNodes = TNumFacetNodes;
    static constexpr SizeType kNumNodes = kNumBeamNodes + kNumFacetNodes; // 5 or 6
    static constexpr SizeType kDim = 3;
    static constexpr SizeType kMatrixSize = kNumNodes * kDim; // 15 or 18

    /// Default constructor (for serialization)
    BeamToSurfaceContactCondition() = default;

    /// Constructor with geometry pointer
    BeamToSurfaceContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry);

    /// Constructor with geometry and properties pointers
    BeamToSurfaceContactCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    /// Copy constructor
    BeamToSurfaceContactCondition(const BeamToSurfaceContactCondition& rOther) = default;

    /// Destructor
    ~BeamToSurfaceContactCondition() override = default;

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

    /// Computes contact potential energy Pi(g) for the current configuration.
    double CalculateContactPotential(const ProcessInfo& rCurrentProcessInfo) const;

    /// Computes max(-g)/R across active Gauss points (0 if none).
    double CalculateMaxPenetrationRatio(const ProcessInfo& rCurrentProcessInfo) const;

    void SetRadius(const double Radius)
    {
        mRadius = Radius;
        mHasExplicitRadius = true;
    }

    void SetPenaltySurface(const double PenaltySurface)
    {
        mPenaltySurface = PenaltySurface;
        mHasExplicitPenaltySurface = true;
    }

    void SetRegularizationGap(const double RegularizationGap)
    {
        mRegularizationGap = RegularizationGap;
        mHasExplicitRegularizationGap = true;
    }

    void SetGaussPoints(const int NumGaussPoints) { mGaussPoints = NumGaussPoints; }
    void SetActiveGaussPointMask(const std::uint32_t Mask) { mActiveGaussPointMask = Mask; }
    std::uint32_t GetActiveGaussPointMask() const { return mActiveGaussPointMask; }

    /// Enables Steinbrecher et al. (2025, eqs. 42-43) averaged surface normal GPTS formulation.
    void SetUseAveragedNormals(const bool UseAveragedNormals) { mUseAveragedNormals = UseAveragedNormals; }
    bool GetUseAveragedNormals() const { return mUseAveragedNormals; }

    void SetAveragedNodalNormals(const std::array<BeamContactKinematics::Vec3, TNumFacetNodes>& rNormals)
    {
        mAveragedNodalNormals = rNormals;
        mHasExplicitAveragedNormals = true;
        mUseAveragedNormals = true;
    }

    std::string Info() const override
    {
        return (TNumFacetNodes == 3)
            ? "BeamToSurfaceTriangle3D3ContactCondition"
            : "BeamToSurfaceQuad3D4ContactCondition";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info() << " #" << Id();
    }

private:
    double mRadius = 0.0;
    bool mHasExplicitRadius = false;

    double mPenaltySurface = 0.0;
    bool mHasExplicitPenaltySurface = false;

    double mRegularizationGap = 0.0;
    bool mHasExplicitRegularizationGap = false;

    int mGaussPoints = 5;
    std::uint32_t mActiveGaussPointMask = 0xFFFFFFFFu;

    bool mUseAveragedNormals = false;
    bool mHasExplicitAveragedNormals = false;
    std::array<BeamContactKinematics::Vec3, TNumFacetNodes> mAveragedNodalNormals = {};

    double ResolveRadius() const;
    double ResolvePenaltySurface() const;
    double ResolveRegularizationGap(const double Radius) const;

    void GetCurrentNodalPositions(std::array<BeamContactKinematics::Vec3, kNumNodes>& rX) const;
    double GetReferenceLengthBeam() const;

    BeamContactKinematics::PointToFacetResult ProjectPointToFacet(
        const BeamContactKinematics::Vec3& rPoint,
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rX) const;

    void CalculateConditionSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool ComputeLHS,
        const bool ComputeRHS) const;

    void AddGaussPointContribution(
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rX,
        const double XiBeam,
        const double Radius,
        const double PenaltySurface,
        const double RegularizationGap,
        const double Weight,
        BoundedMatrix<double, kMatrixSize, kMatrixSize>& rLHS,
        array_1d<double, kMatrixSize>& rRHS,
        const bool ComputeLHS,
        const bool ComputeRHS) const;

    void AddAveragedNormalGaussPointContribution(
        const std::array<BeamContactKinematics::Vec3, kNumNodes>& rX,
        const double XiBeam,
        const double Radius,
        const double PenaltySurface,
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

using BeamToSurfaceTriangle3D3ContactCondition = BeamToSurfaceContactCondition<3>;
using BeamToSurfaceQuad3D4ContactCondition = BeamToSurfaceContactCondition<4>;

} // namespace Kratos
