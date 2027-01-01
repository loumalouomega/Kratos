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
#include "includes/element.h"

namespace Kratos
{

/**
 * @class ForceBasedBeamElement
 * @ingroup StructuralMechanicsApplication
 * @brief Beam with two nodes where the forces of the sections are in exact equilibrium with the ones of the ends, for any law of the section
 * @details The unknowns of the element are the forces of its ends without the motion as a rigid body: the axial force, the torsion and the two moments in each end. The forces of a section in x are a
 * linear function of them plus the ones of the distributed load, so they do not depend on the material. The strains of the sections and the end forces come from a local Newton iteration, where the
 * integral of the strains is the deformation of the element. So one element for each column or beam is enough with plastic hinges. The displacements and the rotations are small.
 *
 * The points are the ones of Gauss-Lobatto, with one in each end: INTEGRATION_ORDER of the properties is their number, 5 by default. In materials with softening the strains go to only one point, and
 * the result depends on its weight. With PLASTIC_HINGE_LENGTH in the properties, the weight of the ends is always this length: there are points in 0 and 8/3 of the length with weights 1 and 3, the
 * same in the other end, and INTEGRATION_ORDER points of Gauss (2 by default) between them. The material must have the same length in REGULARIZATION_LENGTH, if it uses fracture energies.
 *
 * See E. Spacone, V. Ciampi, F. C. Filippou, Comput. Struct. 58 (1996) 71-83; A. Neuenhofer, F. C. Filippou, J. Struct. Eng. 123 (1997) 958-966; and for the hinges
 * M. H. Scott, G. L. Fenves, J. Struct. Eng. 132 (2006) 244-252
 *
 * The constitutive law has the strains (axial, curvature, shear) in 2D and (axial, torsion, curvature y, curvature z, shear y, shear z) in 3D, where the curvatures are the derivatives of the rotations.
 *
 * @tparam TDim 2 or 3
 */
template<std::size_t TDim>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ForceBasedBeamElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(ForceBasedBeamElement);

    static constexpr std::size_t BlockSize = TDim == 3 ? 6 : 3;
    static constexpr std::size_t SystemSize = 2 * BlockSize;
    static constexpr std::size_t StrainSize = TDim == 3 ? 6 : 3;
    /// Axial force, [torsion, moment y in both ends,] moment z in both ends
    static constexpr std::size_t BasicSize = TDim == 3 ? 6 : 3;

    using BasicVector = BoundedVector<double, BasicSize>;
    using BasicMatrix = BoundedMatrix<double, BasicSize, BasicSize>;
    using CompatibilityMatrix = BoundedMatrix<double, BasicSize, SystemSize>;
    using InterpolationMatrix = BoundedMatrix<double, StrainSize, BasicSize>;

    ForceBasedBeamElement() = default;

    ForceBasedBeamElement(IndexType NewId, GeometryType::Pointer pGeometry)
        : Element(NewId, pGeometry) {}

    ForceBasedBeamElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
        : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Clone(IndexType NewId, NodesArrayType const& rThisNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    /// The mass of a displacement with linear interpolation, and the one of the rotations
    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    /// AXIAL_FORCE, and in 2D BENDING_MOMENT, SHEAR_FORCE, AXIAL_STRAIN, BENDING_STRAIN and SHEAR_STRAIN, or the ones with _X, _Y and _Z in 3D. INTEGRATION_WEIGHT is the length of each point
    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    /// INTEGRATION_COORDINATES and the local axes
    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "ForceBasedBeamElement" + std::to_string(TDim) + "D2N"; }

private:
    /// Forces, strains of the sections and deformation. They are always compatible
    struct StateType
    {
        BasicVector Forces = ZeroVector(BasicSize);
        BasicVector Deformations = ZeroVector(BasicSize);
        BasicMatrix Flexibility = ZeroMatrix(BasicSize, BasicSize);
        std::vector<Vector> Strains;
    };

    std::vector<double> mPositions, mWeights; /// Of the points, divided by the length
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLawVector;
    std::vector<Matrix> mElasticMatrices; /// To know the size of the terms of the tangent, and to use them if it is singular
    StateType mState;    /// Of the last iteration, only as the first guess of the next one
    StateType mOldState; /// Of the last step
    double mLargestEnergy = 0.0; /// Scale of the energies
    bool mIsInEquilibrium = true;       /// If the solution of the sections has converged in the last iteration

    double CalculateLength() const;

    /// Rows are the local axes
    BoundedMatrix<double, TDim, TDim> CalculateLocalAxes() const;

    /// Derivatives of the deformations of the element with respect to the global displacements of the nodes
    CompatibilityMatrix CalculateCompatibilityMatrix() const;

    /// Forces of the section in the position X, divided by the length, for each basic force
    InterpolationMatrix CalculateInterpolation(const double X) const;

    /// Forces per unit of length in local axes
    array_1d<double, 3> CalculateDistributedLoad() const;

    /// Forces of the section with the distributed load and without basic forces
    BoundedVector<double, StrainSize> CalculateLoadForces(const double X, const array_1d<double, 3>& rLoad) const;

    void CalculateIntegrationRule();

    /// Solves the element for its current displacements
    void UpdateState(const ProcessInfo& rCurrentProcessInfo);

    /// Newton iteration from a state to other deformations. Returns false if it does not converge
    bool Solve(StateType& rState, const BasicVector& rDeformations, const array_1d<double, 3>& rLoad, const ProcessInfo& rCurrentProcessInfo);

    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, const ProcessInfo& rCurrentProcessInfo);

    void GetNodalVector(Vector& rValues, const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, const int Step) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class ForceBasedBeamElement

} // namespace Kratos
