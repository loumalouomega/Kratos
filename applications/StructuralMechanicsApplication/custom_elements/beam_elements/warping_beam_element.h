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
#include "utilities/quaternion.h"

namespace Kratos
{

/**
 * @class WarpingBeamElement
 * @ingroup StructuralMechanicsApplication
 * @brief Thin-walled beam with two nodes and the warping of Vlasov: the rate of twist is the seventh degree of freedom
 * @details The displacement of the point (y, z) of a section along the axis is
 *      u - y v_s' - z w_s' + w(y, z) a,     a = derivative of the twist
 * where v_s and w_s are the displacements of the shear centre, and w the warping function from it. The nodes are in the centroid, and ROTATION is the one of the section, so the translation of the shear centre is the one of the
 * node plus the turn of the arm. The shear strain is zero. The bending and the twist have cubic functions, and the exact solution of the twist has exponentials, so near the ends with restrained warping some elements are needed.
 *
 * The constitutive law has eight strains, see FiberSectionConstitutiveLaw and WarpingBeamElasticConstitutiveLaw: (axial, torsion, curvature y, curvature z, 0, 0, a', a^2 / 2). The last one is the helix of the fibres, which
 * gives the term of Wagner of the buckling with twist. SHEAR_CENTER_Y and SHEAR_CENTER_Z of the properties are the coordinates of the shear centre from the centroid in the local axes (LOCAL_AXIS_2, like in the other beams).
 *
 * With TLargeRotation = true the local axes follow the element, and the rotations of the sections with respect to them are small: it is valid for any rotation with enough elements, and it gives the lateral buckling, with the
 * twist, and the buckling of columns with flexure and torsion. As in the other corotational beams the increments of ROTATION are turns around the global axes, and the moments too.
 *
 * The degree of freedom WARPING, with the reaction WARPING_MOMENT (the bimoment), has to be added to the solver, in "auxiliary_dofs_list" and "auxiliary_reaction_list". It is continuous between elements with the same node. For
 * other joints see warping_joint_process.py. The inertia of the warping is not considered.
 *
 * See V.Z. Vlasov, Thin-walled elastic beams, 1961; N.S. Trahair, Flexural-torsional buckling of structures, 1993
 *
 * @tparam TLargeRotation If the rotations are large
 */
template<bool TLargeRotation>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) WarpingBeamElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(WarpingBeamElement);

    /// Displacement, rotation and warping
    static constexpr std::size_t BlockSize = 7;
    static constexpr std::size_t SystemSize = 2 * BlockSize;
    static constexpr std::size_t StrainSize = 8;
    /// Elongation, rotations of both ends from the line between the nodes, and rates of twist of both ends, in the local axes
    static constexpr std::size_t DeformationSize = 9;

    using DeformationVector = BoundedVector<double, DeformationSize>;
    using DeformationMatrix = BoundedMatrix<double, DeformationSize, DeformationSize>;

    WarpingBeamElement() = default;

    WarpingBeamElement(IndexType NewId, GeometryType::Pointer pGeometry)
        : Element(NewId, pGeometry) {}

    WarpingBeamElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
        : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Clone(IndexType NewId, NodesArrayType const& rThisNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    /// With zero for the warping, which has no inertia
    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    /// Consistent, with DENSITY, CROSS_AREA, I22 and I33. With large rotations it is the one of the current local axes, without gyroscopic forces
    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Forces and strains of the sections
     * @details AXIAL_FORCE, SHEAR_FORCE_Y, SHEAR_FORCE_Z, BENDING_MOMENT_Y and BENDING_MOMENT_Z (right hand rule), BENDING_MOMENT_X, which is the complete torque around the centroid, and WARPING_MOMENT, the bimoment. And
     * AXIAL_STRAIN, BENDING_STRAIN_X, BENDING_STRAIN_Y, BENDING_STRAIN_Z and INTEGRATION_WEIGHT
     */
    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    /// FORCE and MOMENT in the local axes, INTEGRATION_COORDINATES and the local axes
    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return TLargeRotation ? "LargeRotationWarpingBeamElement3D2N" : "WarpingBeamElement3D2N"; }

private:
    /// Deformations and their derivatives with the displacements
    struct Kinematics
    {
        DeformationVector Deformations = ZeroVector(DeformationSize);
        BoundedMatrix<double, DeformationSize, SystemSize> B = ZeroMatrix(DeformationSize, SystemSize);
        std::array<BoundedMatrix<double, SystemSize, SystemSize>, 7> SecondDerivatives; /// Of the first ones, only with large rotations
        BoundedMatrix<double, 3, 3> Axes; /// The rows are the current local axes
    };

    /// Forces of the element for its deformations
    struct LocalResponse
    {
        DeformationVector Forces = ZeroVector(DeformationSize);
        DeformationMatrix Stiffness = ZeroMatrix(DeformationSize, DeformationSize);
        std::vector<Vector> Strains, Stresses;
    };

    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLawVector;
    std::array<Quaternion<double>, 2> mQuaternions = {Quaternion<double>::Identity(), Quaternion<double>::Identity()}; /// Rotation of the nodes at the end of the last step
    std::array<array_1d<double, 3>, 2> mRotationVectors = {ZeroVector(3), ZeroVector(3)};                              /// ROTATION at the end of the last step

    double CalculateLength() const;

    std::array<double, 2> GetShearCenter() const;

    const GeometryType::IntegrationPointsArrayType& GetPoints() const;

    Quaternion<double> GetQuaternion(const IndexType Node) const;

    void CalculateKinematics(Kinematics& rKinematics) const;

    /// @param Finalize If the laws save their state
    void CalculateLocalResponse(const Kinematics& rKinematics, LocalResponse& rResponse, const ProcessInfo& rCurrentProcessInfo, const bool Finalize = false) const;

    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) const;

    void CalculateMass(MatrixType& rMassMatrix, const BoundedMatrix<double, 3, 3>& rAxes) const;

    void GetNodalVector(Vector& rValues, const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, const int Step) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

}; // Class WarpingBeamElement

} // namespace Kratos
