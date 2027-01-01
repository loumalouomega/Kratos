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
#include "includes/variables.h"

namespace Kratos
{

/**
 * @class EmbeddedBeamInterface
 * @ingroup StructuralMechanicsApplication
 * @brief Common interface of the elements that connect a beam with the solids around it. EmbeddedEntityUtility::LinkBeamInterfaces finds the solids
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) EmbeddedBeamInterface
{
public:
    virtual ~EmbeddedBeamInterface() = default;

    /// Centre of the element, in the initial configuration
    virtual array_1d<double, 3> GetInterfaceCentre() const = 0;

    /// The axis of the beam and the two lateral directions, in the rows. In 2D the last row is not used
    virtual BoundedMatrix<double, 3, 3> GetInterfaceAxes() const = 0;

    /// Nodes of the solids, without repetitions, and the factors that give their mean displacement around the centre
    virtual void SetHostNodes(const std::vector<Node::Pointer>& rNodes, const Vector& rFactors) = 0;

    /// The present relative displacement becomes the one without force, for the piles that are installed in a deformed solid
    virtual void ResetReference() = 0;
};

/**
 * @class EmbeddedBeamInterfaceElement
 * @ingroup StructuralMechanicsApplication
 * @brief Connection, with a constitutive law, of a beam with the solids where it is embedded: piles, anchors, rock bolts and dowels
 * @details The mesh of the solids does not need to match the one of the beam. The relative displacement, solid minus beam, in the axes of the beam is
 *
 *     u_r = R ( sum_j N_j U_j - u_beam )
 *
 * and the law gives the force per unit length s(u_r), with the axial component first. There is one point in the centre of the element: with a linear interpolation more points lock the bending of the beams with two nodes. The rotations of
 * the beam are not used, so the elements can also follow trusses. If the beams have rotations, the one around the axis needs a support.
 *
 * With one node it is the base of a pile, and the law gives a force. The outward direction is LOCAL_AXIS_1 in the data of the element.
 *
 * The displacement of the solid is the mean of the points of the perimeter, or the one of the axis. A force along a line gives a displacement in a solid that increases without limit if the mesh is refined. With the perimeter it converges. See
 * EmbeddedEntityUtility::LinkBeamInterfaces, which must be called before the analysis, and embedded_beam_process.py, which also creates the elements.
 *
 * Small displacements. There is no mass. The geometry only has the nodes of the beam.
 *
 * In the integration point: STRAIN (relative displacement) and CAUCHY_STRESS_VECTOR (force per unit length, or force in the base) in the axes of the element, FORCE (the one on the beam, in global axes), INTEGRATION_WEIGHT, LOCAL_AXIS_1,
 * LOCAL_AXIS_2, LOCAL_AXIS_3, INTEGRATION_COORDINATES and the variables of the law.
 *
 * Reference: P. de Buhan, B. Sudret, "Micropolar multiphase model for materials reinforced by linear inclusions", European Journal of Mechanics A/Solids 19 (2000), for the idea of the beams as a second phase with an interaction force.
 *
 * @tparam TDimension 2 or 3
 * @tparam TNumberOfNodes 2, or 1 for the base
 */
template<std::size_t TDimension, std::size_t TNumberOfNodes>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) EmbeddedBeamInterfaceElement
    : public Element,
      public EmbeddedBeamInterface
{
public:
    using BaseType = Element;

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(EmbeddedBeamInterfaceElement);

    EmbeddedBeamInterfaceElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry) : BaseType(NewId, pGeometry) {}

    EmbeddedBeamInterfaceElement(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) : BaseType(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rThisNodes,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<EmbeddedBeamInterfaceElement>(NewId, GetGeometry().Create(rThisNodes), pProperties);
    }

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<EmbeddedBeamInterfaceElement>(NewId, pGeometry, pProperties);
    }

    array_1d<double, 3> GetInterfaceCentre() const override;

    BoundedMatrix<double, 3, 3> GetInterfaceAxes() const override;

    void SetHostNodes(const std::vector<Node::Pointer>& rNodes, const Vector& rFactors) override;

    void ResetReference() override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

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

    using BaseType::CalculateOnIntegrationPoints;

    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;
    void CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    std::string Info() const override { return "EmbeddedBeamInterfaceElement #" + std::to_string(Id()); }

protected:
    EmbeddedBeamInterfaceElement() = default;

private:
    ConstitutiveLaw::Pointer mpConstitutiveLaw;
    PointerVector<Node> mHostNodes;
    Vector mHostFactors;
    array_1d<double, 3> mReference = ZeroVector(3); /// Relative displacement without force, in global axes

    /// The nodes of the beam and the ones of the solids, with the factor of the relative displacement
    template<class TFunction>
    void ForEachNode(TFunction&& rFunction) const;

    std::size_t GetSystemSize() const { return TDimension * (TNumberOfNodes + mHostNodes.size()); }

    /// The length of the element, or 1 in the base
    double GetWeight() const;

    /// In global axes, without the reference
    array_1d<double, 3> CalculateRelativeDisplacement() const;

    /// Values of the point, for the law
    struct PointResponse
    {
        Vector Strain = ZeroVector(TDimension), Stress = ZeroVector(TDimension), ShapeFunctions = ScalarVector(TNumberOfNodes, 1.0 / TNumberOfNodes);
        Matrix Tangent = ZeroMatrix(TDimension, TDimension);
        BoundedMatrix<double, 3, 3> Axes;
    };

    template<class TFunction>
    void CallLaw(
        PointResponse& rPoint,
        const ProcessInfo& rCurrentProcessInfo,
        const bool ComputeTangent,
        TFunction&& rFunction) const;

    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
