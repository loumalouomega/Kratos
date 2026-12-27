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
 * @class BeamToSurfaceMortarTyingCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Steinbrecher-type penalty-regularised mortar tying condition between a 3D 2-node beam segment
 *        and a 3D solid boundary facet (Triangle3D3 or Quadrilateral3D4).
 *
 * Uses dual linear mortar shape functions Phi_0(xi) = 2 - 3*xi, Phi_1(xi) = 3*xi - 1 on [0, 1]
 * so the mortar matrix D = diag(L0/2, L0/2) is strictly diagonal with kappa = diag(D)^{-1} = 2/L0.
 * Assembles translational mortar penalty (eps_r) on DISPLACEMENT DOFs of beam + solid nodes,
 * satisfying exact partition of unity for constant-stress transfer (Steinbrecher et al. 2025).
 *
 * Geometry node ordering: [beam_0, beam_1, facet_0, ..., facet_{TNumFacetNodes-1}].
 */
template <std::size_t TNumFacetNodes>
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) BeamToSurfaceMortarTyingCondition
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BeamToSurfaceMortarTyingCondition);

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
    static constexpr SizeType kNumNodes = kNumBeamNodes + kNumFacetNodes;
    static constexpr SizeType kDim = 3;
    static constexpr SizeType kMatrixSize = kNumNodes * kDim; // 15 (Tri3) or 18 (Quad4)

    BeamToSurfaceMortarTyingCondition() = default;

    BeamToSurfaceMortarTyingCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry);

    BeamToSurfaceMortarTyingCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties);

    BeamToSurfaceMortarTyingCondition(const BeamToSurfaceMortarTyingCondition& rOther) = default;

    ~BeamToSurfaceMortarTyingCondition() override = default;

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

    void SetPenaltyTranslational(const double EpsR)
    {
        mPenaltyTranslational = EpsR;
        mHasExplicitPenalty = true;
    }

    void SetGaussPoints(const int NumGaussPoints)
    {
        mGaussPoints = NumGaussPoints;
    }

    /// Sets the reference integration sub-interval [xi_start, xi_end] on the beam segment that projects onto this facet.
    void SetIntegrationInterval(const double XiStart, const double XiEnd)
    {
        mXiStart = XiStart;
        mXiEnd = XiEnd;
    }

    std::string Info() const override
    {
        return (TNumFacetNodes == 3)
            ? "BeamToSurfaceTriangle3D3MortarTyingCondition"
            : "BeamToSurfaceQuad3D4MortarTyingCondition";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info() << " #" << Id();
    }

private:
    double mPenaltyTranslational = 0.0;
    bool mHasExplicitPenalty = false;
    int mGaussPoints = 5;
    double mXiStart = 0.0;
    double mXiEnd = 1.0;

    double ResolvePenalty() const;

    void CalculateConditionSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool ComputeLHS,
        const bool ComputeRHS) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;
};

using BeamToSurfaceTriangle3D3MortarTyingCondition = BeamToSurfaceMortarTyingCondition<3>;
using BeamToSurfaceQuad3D4MortarTyingCondition = BeamToSurfaceMortarTyingCondition<4>;

} // namespace Kratos
