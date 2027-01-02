// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//
#pragma once

// System includes

// External includes

// Project includes
#include "includes/condition.h"
#include "includes/element.h"

// Application includes

namespace Kratos
{

/**
 * @class NitscheContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Contact without multipliers, with the stress of the solid of the slave side (method of Nitsche)
 * @details In each point of the slave surface, with the traction T(u) of its element, the normal n, the penetration g, and y = STABILIZATION_FACTOR h / E:
 *      P = T.n - g / y,     normal contact traction [P]_- = min(P, 0)
 *      int t y (q - T) dT - int q.(dx1 - dx2),      q = [P]_- n + Q
 * where Q is the projection of the tangential part of T - s / y, with the slip of the step s, in the disc of the limit of friction. Without friction only the normal part of T is in the first integral.
 * NITSCHE_SYMMETRY_FACTOR is t: 1 symmetric, which needs a small STABILIZATION_FACTOR, 0 the simplest one (by default), and -1 stable for any positive value. The exact solution fulfils the three of them, whatever y is.
 * The size h is the volume of the element divided by the area of its face, and E the modulus of confined compression. With linear triangles and tetrahedra t = 1 is stable with a factor lower than 1.
 * The degrees of freedom are the displacements of the element and of the master face. The stress comes from the integration points of the element, extrapolated to the surface, so any constitutive law can be used. The
 * elements are the ones of small displacements and the total Lagrangian ones, not axisymmetric. The points are fixed in the slave surface in each step, and their projection is the nearest point of the master face.
 * The stress is calculated while other threads use the same element, so its law can not write its state in CalculateMaterialResponse.
 * The tangent has all the terms but the second derivative of the stress with the displacements, which is multiplied by the residual of the condition of contact.
 * See F. Chouly, P. Hild, Y. Renard, Symmetric and non-symmetric variants of Nitsche's method for contact problems in elasticity, Math. Comp. 84 (2015)
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) NitscheContactCondition
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION( NitscheContactCondition );

    /// Integration point
    struct IntegrationPointData
    {
        array_1d<double, 3> SlaveLocal = ZeroVector(3);   /// In the slave face
        array_1d<double, 3> MasterLocal = ZeroVector(3);  /// In the master one, beginning of the search of the projection
        double Weight = 0.0;                              /// Weight in the local coordinates of the slave face
        array_1d<double, 3> SlipDirection = ZeroVector(3); /// In the last iteration, null without slip
        bool IsReversed = false;                          /// The direction is the opposite one in this iteration, so the point is considered fixed
    };

    /// Values in an integration point
    struct PointResults
    {
        array_1d<double, 3> Normal;    /// Towards the master side
        array_1d<double, 3> Traction;  /// Of the contact, in the slave side
        double Penetration;
        double Area;                   /// In the reference configuration
        Vector Functions;              /// Of the nodes of the slave face
        array_1d<double, 3> SlipDirection; /// Null without slip
        IndexType Index;               /// Of the integration point
    };

    NitscheContactCondition() = default;

    NitscheContactCondition(IndexType NewId, GeometryType::Pointer pGeometry) : Condition(NewId, pGeometry) {}

    NitscheContactCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) : Condition(NewId, pGeometry, pProperties) {}

    /**
     * @param pGeometry The slave face
     * @param pParent The element of that face
     * @param pMaster The master face
     * @param rPoints The integration points
     */
    NitscheContactCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties, Element::Pointer pParent, GeometryType::Pointer pMaster, const std::vector<IntegrationPointData>& rPoints);

    Condition::Pointer Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rConditionalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    /// Points where the slip changes its sense. A direct change between the two senses would be repeated in all the iterations, so they stick in one iteration
    void InitializeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override { rMassMatrix.resize(0, 0, false); }

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override { rDampingMatrix.resize(0, 0, false); }

    /// Values of the contact in the integration points
    std::vector<PointResults> CalculateResults(const ProcessInfo& rCurrentProcessInfo) const;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "NitscheContactCondition"; }

private:
    Element::Pointer mpParent = nullptr;
    GeometryType::Pointer mpMaster = nullptr;
    std::vector<IntegrationPointData> mPoints;

    IndexType GetSystemSize() const;

    /// Node of the element, and then of the master face
    const Node& GetNode(const IndexType Index) const;

    /// @param pLeftHandSideMatrix, pRightHandSideVector, pResults Null if they are not needed
    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, std::vector<PointResults>* pResults, const ProcessInfo& rCurrentProcessInfo) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
}; // Class NitscheContactCondition

} // namespace Kratos
