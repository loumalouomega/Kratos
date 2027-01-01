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
 * @class PerfectlyMatchedLayerElement
 * @ingroup StructuralMechanicsApplication
 * @brief Elastic solid that absorbs the waves of any angle, in 2D and 3D, for a layer around of the model with its outer side fixed
 * @details Each coordinate is stretched with l_i = a_i(x_i) + b_i(x_i) / (i w), where a_i = 1 + PML_STRETCHING_i and b_i = PML_ATTENUATION_i, which are non historical values of the nodes. They are zero in the boundary with
 * the model. In time, with displacements u as the only unknowns (q_i is the product of the other stretchings),
 *
 *     a_j G_ij' + b_j G_ij = d(u_i')/dx_j,      s = C sym(G),      div(q_j s_ij) = rho ( l_1 l_2 l_3 ) u_i''
 *
 * The factors 1 / (i w) are integrals in time. They and the gradient G are in the state of each integration point, and they are calculated with the trapezoidal rule. The matrices are symmetric.
 * It starts from rest, without static stresses: the static loads must be in an analysis without this layer, and here only the change of the displacements. In 2D it is plane strain, or plane stress if the law of the
 * properties is. The material is elastic with YOUNG_MODULUS and POISSON_RATIO, and the law is not used for anything else.
 *
 * References: U. Basu, A.K. Chopra, Perfectly matched layers for transient elastodynamics of unbounded domains, Int. J. Numer. Meth. Eng. 59, 2004, for the equations. They use another form of the strains.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) PerfectlyMatchedLayerElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(PerfectlyMatchedLayerElement);

    using Array3 = array_1d<double, 3>;

    PerfectlyMatchedLayerElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry)
        : Element(NewId, pGeometry) {}

    PerfectlyMatchedLayerElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties)
        : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<PerfectlyMatchedLayerElement>(NewId, GetGeometry().Create(rThisNodes), pProperties);
    }

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<PerfectlyMatchedLayerElement>(NewId, pGeometry, pProperties);
    }

    IntegrationMethod GetIntegrationMethod() const override { return GetGeometry().GetDefaultIntegrationMethod(); }

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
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

    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void AddExplicitContribution(
        const VectorType& rRHSVector,
        const Variable<VectorType>& rRHSVariable,
        const Variable<double>& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo) override;

    void AddExplicitContribution(
        const VectorType& rRHSVector,
        const Variable<VectorType>& rRHSVariable,
        const Variable<Array3>& rDestinationVariable,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "PerfectlyMatchedLayerElement #" + std::to_string(Id()); }

private:
    using Tensor = BoundedMatrix<double, 3, 3>;

    /// Of each integration point. The integrals in time start at the beginning of the analysis
    struct PointState
    {
        Tensor DisplacementGradient = ZeroMatrix(3, 3);   /// d(u_i)/dx_j
        Tensor StretchedGradient = ZeroMatrix(3, 3);      /// G
        Tensor Stress = ZeroMatrix(3, 3);
        Tensor StressIntegral = ZeroMatrix(3, 3);
        Tensor StressSecondIntegral = ZeroMatrix(3, 3);   /// Only in 3D, like the next ones
        Array3 Displacement = ZeroVector(3);
        Array3 DisplacementIntegral = ZeroVector(3);
    };

    /// The stretching in an integration point
    struct PointStretching
    {
        Array3 A, B;
        double Mass, Damping, Stiffness, Integral; /// The coefficients of the product of the three stretchings
    };

    std::vector<PointState> mStates;

    PointStretching CalculateStretching(const Vector& rN) const;

    PointState CalculateState(
        const IndexType Point,
        const PointStretching& rStretching,
        const Vector& rN,
        const Matrix& rDN_DX,
        const double DeltaTime) const;

    void CalculateAll(
        Matrix* pLeftHandSide,
        Vector* pRightHandSide,
        const ProcessInfo& rCurrentProcessInfo) const;

    /// Of Coefficient(stretching) in the density
    template<class TFunction>
    void CalculateInertiaMatrix(
        Matrix& rMatrix,
        TFunction&& Coefficient) const;

    void GetNodalVector(
        const Variable<Array3>& rVariable,
        Vector& rValues,
        const int Step) const;

    /// Calls rFunction(point, weight, N, DN_DX) in each integration point
    template<class TFunction>
    void ForEachPoint(TFunction&& rFunction) const;

    friend class Serializer;

    PerfectlyMatchedLayerElement() = default;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
