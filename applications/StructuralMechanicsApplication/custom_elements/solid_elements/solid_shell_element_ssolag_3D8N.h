// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <array>

// External includes

// Project includes
#include "base_solid_element.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class SolidShellElementSsolag3D8N
 * @ingroup StructuralMechanicsApplication
 * @brief Total Lagrangian hexahedral solid-shell element with one integration point in the plane of the shell
 * @details Follows F.G. Flores, "A simple reduced integration hexahedral solid-shell element for large strains",
 * CMAME 303 (2016) 260-287, https://doi.org/10.1016/j.cma.2016.01.013. The paper calls this element "SS". It is NOT the element that the paper calls "Solag".
 *
 * Conventions:
 * - Nodes 1-4 define the lower face (zeta = -1) and nodes 5-8 the upper one (zeta = +1). Zeta is the thickness direction. There is no cure for the trapezoidal locking.
 * - The right Cauchy-Green tensor C is modified directly, by components in the local axes (t1, t2, t3) of the element centre. t3 is normal to the middle surface and t1 follows the xi direction.
 * - Voigt order: 11, 22, 33, 12, 23, 13, with engineering shear strains.
 * - The deformation gradient given to the constitutive law refers to the global axes in the current configuration and to the local axes in the reference one.
 *   Therefore the Green-Lagrange strains, the PK2 stresses and the constitutive matrix are in local axes, while the Cauchy stresses are in global axes.
 * - The in-plane Jacobian is J_ij = t_i * dX/dxi_j, so the covariant components are transformed to the local axes with its inverse transposed.
 *
 * MEMBRANE_STABILIZATION_SSOLAG_ELEMENT and SHEAR_STABILIZATION_SSOLAG_ELEMENT (in the properties) are the factors of the hourglass stabilization, 0.15 by default as in the paper.
 * They multiply YOUNG_MODULUS and the shear modulus. The stiffness has also the geometric part of the stabilization, which is not in the paper.
 * The membrane stabilization only uses the 12 component, so it depends (slightly, in distorted elements) on which side is the first one.
 *
 * The transverse normal component has one enhanced parameter, C33 = C33_centre * exp(2 * ALPHA_EAS * zeta), which does not modify C13 and C23.
 * It is solved in each evaluation of the element for the current displacements, so the result does not depend on the previous calls, and it is condensed in the local system.
 *
 * With ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT (in the properties) the enhancement is applied to the third column of F, so C13 and C23 are multiplied by exp(ALPHA_EAS * zeta) too.
 * This is a prototype to compare with the formulation of the paper, it is not used by default.
 *
 * With PURE_EXPLICIT_RHS_COMPUTATION (in the properties) the parameter is not solved. It is updated twice in each step, equations (92) and (93) of the paper:
 * with its residual when the internal forces are calculated, and with the increment of the displacements in FinalizeNonLinearIteration. The constitutive matrix is not calculated, the elastic one is used.
 *
 * The results on the integration points are given on the 8 points of the rule 2x2x2 of the hexahedron, which is the one that the output processes expect.
 * They are interpolated from the points across the thickness, so they are the same on the 4 points of each layer. With 2 points across the thickness the values are exact.
 * The values of each point across the thickness can be obtained from its constitutive law (CONSTITUTIVE_LAW), as this output is not interpolated.
 *
 * With CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT (in the properties) the constitutive law receives the logarithmic strain ln(C) / 2 instead of the Green-Lagrange one,
 * and its stress and constitutive matrix are transformed to PK2 and dS/dE. It must be a law that works with the strain given by the element (small strains).
 *
 * INTEGRATION_ORDER (in the properties) chooses the number of points across the thickness, as in the SPRISM element: 0, 1, 2, 3, 4 give 2, 3, 5, 7, 11 points. The default is 2 points.
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) SolidShellElementSsolag3D8N
    : public BaseSolidElement
{
public:
    ///@name Type Definitions
    ///@{

    /// The base element type
    using BaseType = BaseSolidElement;

    /// Counted pointer of SolidShellElementSsolag3D8N
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(SolidShellElementSsolag3D8N);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructors
    SolidShellElementSsolag3D8N(IndexType NewId, GeometryType::Pointer pGeometry);
    SolidShellElementSsolag3D8N(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties);

    /// Copy constructor
    SolidShellElementSsolag3D8N(SolidShellElementSsolag3D8N const& rOther) = default;

    /// Destructor
    ~SolidShellElementSsolag3D8N() override = default;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Creates a new element
     * @param NewId The Id of the new created element
     * @param pGeom The pointer to the geometry of the element
     * @param pProperties The pointer to property
     * @return The pointer to the created element
     */
    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties
        ) const override;

    /**
     * @brief Creates a new element
     * @param NewId The Id of the new created element
     * @param rThisNodes The array containing nodes
     * @param pProperties The pointer to property
     * @return The pointer to the created element
     */
    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties
        ) const override;

    /**
     * @brief Creates a new element and copies the data of this one
     * @param NewId The Id of the new created element
     * @param rThisNodes The array containing nodes
     * @return The pointer to the created element
     */
    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rThisNodes
        ) const override;

    /**
     * @brief Chooses the integration rule and initializes the constitutive laws
     * @param rCurrentProcessInfo The current process info instance
     */
    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Updates the enhanced parameter with the increment of the displacements, in the explicit case
     * @param rCurrentProcessInfo The current process info instance
     */
    void FinalizeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Updates the constitutive laws and the reduction of the membrane stabilization due to the plastic strains
     * @param rCurrentProcessInfo The current process info instance
     */
    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief The points across the thickness are not provided by the geometry
     */
    bool UseGeometryIntegrationMethod() const override
    {
        return false;
    }

    /**
     * @brief The rule of the results on the integration points, not the one of the element
     */
    IntegrationMethod GetIntegrationMethod() const override
    {
        return GeometryData::IntegrationMethod::GI_GAUSS_2;
    }

    /**
     * @brief The integration points used by the element: one point in the plane, Gauss-Legendre across the thickness
     */
    const GeometryType::IntegrationPointsArrayType IntegrationPoints() const override;

    /**
     * @brief The integration points used by the element
     * @param ThisMethod Not used, the rule only depends on INTEGRATION_ORDER
     */
    const GeometryType::IntegrationPointsArrayType IntegrationPoints(IntegrationMethod ThisMethod) const override;

    /**
     * @brief The shape functions on the integration points used by the element
     * @param ThisMethod Not used, the rule only depends on INTEGRATION_ORDER
     */
    const Matrix& ShapeFunctionsValues(IntegrationMethod ThisMethod) const override;

    /**
     * @brief Calculates the mass matrix. The consistent one is fully integrated, as the rule of the element would give a singular matrix
     * @param rMassMatrix The elemental mass matrix
     * @param rCurrentProcessInfo The current process info instance
     */
    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief Calculates the lumped mass vector
     * @param rLumpedMassVector The elemental lumped mass vector
     * @param rCurrentProcessInfo The current process info instance
     */
    void CalculateLumpedMassVector(
        VectorType& rLumpedMassVector,
        const ProcessInfo& rCurrentProcessInfo
        ) const override;

    // The results on the 8 points of the rule given by GetIntegrationMethod
    using BaseType::CalculateOnIntegrationPoints;

    void CalculateOnIntegrationPoints(
        const Variable<bool>& rVariable,
        std::vector<bool>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateOnIntegrationPoints(
        const Variable<int>& rVariable,
        std::vector<int>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 3>>& rVariable,
        std::vector<array_1d<double, 3>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 6>>& rVariable,
        std::vector<array_1d<double, 6>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief Calculates a vector on the integration points
     * @details The Cauchy stresses are obtained here from the PK2 ones, as the small strain laws return the PK2 stresses (in local axes) for any stress measure
     * @param rVariable The variable to be calculated
     * @param rOutput The values
     * @param rCurrentProcessInfo The current process info instance
     */
    void CalculateOnIntegrationPoints(
        const Variable<Vector>& rVariable,
        std::vector<Vector>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    void CalculateOnIntegrationPoints(
        const Variable<Matrix>& rVariable,
        std::vector<Matrix>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief Checks the input of the element
     * @param rCurrentProcessInfo The current process info instance
     */
    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        std::stringstream buffer;
        buffer << "SSOLAG solid-shell Element #" << Id();
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}

protected:
    ///@name Protected Type Definitions
    ///@{

    /// Values at the middle of a side of a face. The tangent direction is eta on the sides A and C, and xi on the sides B and D
    struct SidePoint
    {
        double Weight = 0.0;                                            /// In-plane Jacobian over its sum on the face
        BoundedMatrix<double, 4, 2> InPlaneDerivatives;                 /// Derivatives along t1 and t2 (nodes of the face)
        array_1d<double, 8> TangentDerivatives;                         /// Derivatives along the side
        array_1d<double, 8> NormalDerivatives;                          /// Derivatives along t3
        double C12 = 0.0;                                               /// In-plane shear component of C
        double CovariantShear = 0.0;                                    /// Covariant transverse shear component of C along the side
        array_1d<double, 24> B12;                                       /// Derivatives of C12
        array_1d<double, 24> BCovariantShear;                           /// Derivatives of CovariantShear
    };

    /// Modified components of C on a face, and their derivatives with respect to the displacements
    struct FaceStrains
    {
        std::array<SidePoint, 4> SidePoints;                            /// A (-1, 0), B (0, -1), C (1, 0), D (0, 1)
        BoundedMatrix<double, 2, 2> CovariantToLocal;                   /// Inverse transposed of the in-plane Jacobian at the face centre
        array_1d<double, 3> CMembrane;                                  /// C11, C22, C12
        array_1d<double, 2> CShear;                                     /// C13, C23
        BoundedMatrix<double, 3, 24> BMembrane;                         /// d(C11/2), d(C22/2), dC12
        BoundedMatrix<double, 2, 24> BShear;                            /// dC13, dC23
    };

    /// The assumed strains of the element
    struct AssumedStrains
    {
        BoundedMatrix<double, 3, 3> LocalAxes;                          /// Local axes at the element centre, by columns
        std::array<FaceStrains, 2> Faces;                               /// Lower and upper faces
        array_1d<double, 8> NormalDerivatives;                          /// Derivatives along t3 at the element centre
        double CNormal = 0.0;                                           /// C33 at the element centre, without the enhanced parameter
        BoundedMatrix<double, 1, 24> BNormal;                           /// d(CNormal/2)
    };

    /// Terms of the condensation of the enhanced parameter, equations (76), (86) and (87) of the paper
    struct EnhancedOperators
    {
        double Residual = 0.0;                                          /// r_alpha
        double Stiffness = 0.0;                                         /// k_alpha = d(r_alpha)/d(alpha)
        array_1d<double, 24> Coupling = ZeroVector(24);                 /// H = d(r_alpha)/du
    };

    ///@}
    ///@name Protected Operations
    ///@{

    /// Default constructor, needed for serialization
    SolidShellElementSsolag3D8N() : BaseSolidElement()
    {
    }

    /**
     * @brief Calculates both the RHS and the LHS
     * @param rLeftHandSideMatrix The LHS
     * @param rRightHandSideVector The RHS
     * @param rCurrentProcessInfo The current process info instance
     * @param CalculateStiffnessMatrixFlag The flag to set if compute the LHS
     * @param CalculateResidualVectorFlag The flag to set if compute the RHS
     */
    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag
        ) override;

    /**
     * @brief Updates the kinematic variables of an integration point
     * @param rThisKinematicVariables The kinematic variables to be calculated
     * @param PointNumber The integration point considered
     * @param rIntegrationMethod The integration method considered
     */
    void CalculateKinematicVariables(
        KinematicVariables& rThisKinematicVariables,
        const IndexType PointNumber,
        const GeometryType::IntegrationMethod& rIntegrationMethod
        ) override;

    /**
     * @brief Calculates the assumed strains, which are common to all the integration points
     * @param rAssumedStrains The assumed strains to be calculated
     */
    void CalculateAssumedStrains(AssumedStrains& rAssumedStrains) const;

    /**
     * @brief Interpolates the assumed strains in an integration point
     * @param rThisKinematicVariables The kinematic variables to be calculated
     * @param rAssumedStrains The assumed strains
     * @param Alpha The enhanced parameter
     * @param PointNumber The integration point considered
     */
    void CalculateKinematicVariables(
        KinematicVariables& rThisKinematicVariables,
        const AssumedStrains& rAssumedStrains,
        const double Alpha,
        const IndexType PointNumber
        ) const;

    /**
     * @brief Adds the contribution of an integration point to the terms of the enhanced parameter
     * @param rOperators The terms to be updated
     * @param rThisKinematicVariables The kinematic variables of the point
     * @param rThisConstitutiveVariables The stresses and the constitutive matrix of the point
     * @param Zeta The local coordinate across the thickness
     * @param Weight The integration weight
     */
    void AddEnhancedOperators(
        EnhancedOperators& rOperators,
        const KinematicVariables& rThisKinematicVariables,
        const ConstitutiveVariables& rThisConstitutiveVariables,
        const double Zeta,
        const double Weight
        ) const;

    /**
     * @brief Solves the enhanced parameter for the current displacements, and saves it in ALPHA_EAS
     * @param rAssumedStrains The assumed strains
     * @param rCurrentProcessInfo The current process info instance
     * @return If the solution has converged
     */
    bool SolveEnhancedParameter(
        const AssumedStrains& rAssumedStrains,
        const ProcessInfo& rCurrentProcessInfo
        );

    /**
     * @brief The logarithmic strain is given to the constitutive law. The Green-Lagrange one is calculated by the law
     */
    bool UseElementProvidedStrain() const override;

    /**
     * @brief Sets the input of the constitutive law. It includes the logarithmic strain when it is considered
     */
    void SetConstitutiveVariables(
        KinematicVariables& rThisKinematicVariables,
        ConstitutiveVariables& rThisConstitutiveVariables,
        ConstitutiveLaw::Parameters& rValues,
        const IndexType PointNumber,
        const GeometryType::IntegrationPointsArrayType& IntegrationPoints
        ) override;

    /**
     * @brief Calls the constitutive law. The results are always the Green-Lagrange strain, the PK2 stress and dS/dE
     */
    void CalculateConstitutiveVariables(
        KinematicVariables& rThisKinematicVariables,
        ConstitutiveVariables& rThisConstitutiveVariables,
        ConstitutiveLaw::Parameters& rValues,
        const IndexType PointNumber,
        const GeometryType::IntegrationPointsArrayType& IntegrationPoints,
        const ConstitutiveLaw::StressMeasure ThisStressMeasure = ConstitutiveLaw::StressMeasure_PK2,
        const bool IsElementRotated = true
        ) override;

    /**
     * @brief Adds the hourglass stabilization
     * @param rLeftHandSideMatrix The LHS
     * @param rRightHandSideVector The RHS
     * @param rAssumedStrains The assumed strains
     * @param CalculateStiffnessMatrixFlag The flag to set if compute the LHS
     * @param CalculateResidualVectorFlag The flag to set if compute the RHS
     */
    void CalculateAndAddStabilization(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const AssumedStrains& rAssumedStrains,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag
        ) const;

    /**
     * @brief The elastic constants of the stabilization: J0 * E * MEMBRANE_STABILIZATION and J0 * G * SHEAR_STABILIZATION
     */
    array_1d<double, 2> CalculateStabilizationModuli() const;

    ///@}
    ///@name Protected member Variables
    ///@{

    /// Elastic part of the in-plane shear strain on each face, which reduces the membrane stabilization. From the last converged step
    array_1d<double, 2> mElasticStrainRatios = ScalarVector(2, 1.0);

    /// H / k_alpha of the last internal forces, and its product by the displacements already considered. Only for the explicit update, inside of a step
    array_1d<double, 24> mExplicitCoupling = ZeroVector(24);
    double mExplicitReference = 0.0;

    ///@}

private:
    ///@name Private Operations
    ///@{

    /**
     * @brief Interpolates the values of the points across the thickness to the points of the output
     * @param rValues The values, which are replaced by the ones of the output
     */
    template<class TDataType>
    void InterpolateToOutputPoints(std::vector<TDataType>& rValues) const;

    /**
     * @brief If the enhanced parameter is updated explicitly
     */
    bool IsExplicit() const;

    /**
     * @brief If the enhanced parameter also modifies the transverse shear
     */
    bool IsDeformationGradientEnhanced() const;

    /**
     * @brief The product of the explicit coupling vector by the current displacements
     */
    double CalculateExplicitCouplingProduct() const;

    /**
     * @brief Calculates the local derivatives of the shape functions and the Jacobian, both in the reference configuration
     * @param Xi The first local coordinate
     * @param Eta The second local coordinate
     * @param Zeta The local coordinate across the thickness
     * @param rDN_De The derivatives of the shape functions
     * @param rJ0 The Jacobian
     */
    void CalculateReferenceJacobian(
        const double Xi,
        const double Eta,
        const double Zeta,
        Matrix& rDN_De,
        BoundedMatrix<double, 3, 3>& rJ0
        ) const;

    /**
     * @brief Calculates the modified components of C related to a face
     * @param rFace The strains of the face to be calculated
     * @param FaceIndex 0 for the lower face, 1 for the upper one
     * @param rLocalAxes The local axes at the element centre
     * @param rCurrentPosition The current position of the nodes
     */
    void CalculateFaceStrains(
        FaceStrains& rFace,
        const IndexType FaceIndex,
        const BoundedMatrix<double, 3, 3>& rLocalAxes,
        const BoundedMatrix<double, 8, 3>& rCurrentPosition
        ) const;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    // The stabilization factors are always read from the properties
    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    ///@}
}; // class SolidShellElementSsolag3D8N

///@}

} // namespace Kratos
