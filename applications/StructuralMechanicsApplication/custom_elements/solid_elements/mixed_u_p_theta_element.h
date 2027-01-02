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
#include "custom_elements/solid_elements/base_solid_element.h"

namespace Kratos
{

/**
 * @class MixedUPThetaElement
 * @ingroup StructuralMechanicsApplication
 * @brief Solid with three fields, displacement, pressure and volumetric strain, for materials that do not change their volume or hardly do it: plasticity of metals, rubber, soils without drainage
 * @details It is the functional of Simo, Taylor and Pister:  W(F*) + p (ln J - t),  F* = (exp(t) / J)^(1/n) F,  so
 *
 *     u:  integral (dev(T) + p I) : grad(du) = loads        p:  integral (ln J - t) dp = 0        t:  integral (tr(T) / n - p) dt = 0
 *
 * where T is the Kirchhoff stress of the law with F*. The logarithmic strain of F* is the one of F with its trace replaced by t, as in the formulations with logarithmic strains. So any law for finite strains can be used: hyperelastic, or the ones of
 * small strains with the logarithmic wrappers. With TIsFinite = false it is the same with small strains. The law gives all the response, also the volumetric one.
 *
 * - PRESSURE is the mean Kirchhoff stress, positive in tension, and VOLUMETRIC_STRAIN is t, the logarithm of the change of volume. They only exist in the corner nodes, with linear functions.
 * - n is 3, and 2 in plane strain, where the law must keep the strain out of the plane equal to zero. There PRESSURE is the mean of the two stresses of the plane.
 * - The geometries of second order fulfil the inf-sup condition (Taylor and Hood). The linear triangles and tetrahedra do not, and have a term with the difference of the pressure and its mean in the element,
 *       - STABILIZATION_FACTOR / G  integral (p - mean(p)) (dp - mean(dp)),    with the factor 1 by default. It needs the elastic constants in the properties. Linear quadrilaterals and hexahedra have it too.
 * - PENALTY_COEFFICIENT (a stress) in the properties, only with small strains, adds 1/2 penalty (tr(e) - t)^2 to the energy. The solution does not change, but the displacements fulfil the relation between the volumes in each point and not only
 *   in mean, which the strains concentrated in an element need. See limit_analysis.py
 * - The laws with 4 strains are axisymmetric, around the axis Y.
 * - The damping of Rayleigh has the mass and the matrix of the displacements without the one of the pressure, so RAYLEIGH_BETA does not damp the changes of volume.
 *
 * The matrix is symmetric if the one of the law is, and it is not positive: the iterative solvers need to be for saddle-point problems.
 *
 * J.C. Simo, R.L. Taylor, K.S. Pister, Variational and projection methods for the volume constraint in finite deformation elasto-plasticity, CMAME 51, 1985. R.L. Taylor, A mixed-enhanced formulation for tetrahedral finite elements, IJNME 47, 2000.
 * C.R. Dohrmann, P.B. Bochev, A stabilized finite element method for the Stokes problem based on polynomial pressure projections, IJNMF 46, 2004.
 */
template<bool TIsFinite>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) MixedUPThetaElement
    : public BaseSolidElement
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(MixedUPThetaElement);

    MixedUPThetaElement(IndexType NewId, GeometryType::Pointer pGeometry) : BaseSolidElement(NewId, pGeometry) {}

    MixedUPThetaElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) : BaseSolidElement(NewId, pGeometry, pProperties) {}

    MixedUPThetaElement(MixedUPThetaElement const& rOther) = default;

    Element::Pointer Create(IndexType NewId, NodesArrayType const& rNodes, PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<MixedUPThetaElement>(NewId, GetGeometry().Create(rNodes), pProperties);
    }

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<MixedUPThetaElement>(NewId, pGeometry, pProperties);
    }

    Element::Pointer Clone(IndexType NewId, NodesArrayType const& rNodes) const override;

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    std::string Info() const override { return "MixedUPThetaElement #" + std::to_string(Id()); }

    void PrintInfo(std::ostream& rOStream) const override { rOStream << Info(); }

protected:
    MixedUPThetaElement() : BaseSolidElement() {}

    /// One point is not enough for the products of linear functions, so the linear triangles and tetrahedra do not use the one of their geometry
    bool UseGeometryIntegrationMethod() const override;

    bool UseElementProvidedStrain() const override { return !TIsFinite; }

    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag) override;

    /// The ones that the law needs: F* and its determinant
    void CalculateKinematicVariables(
        KinematicVariables& rThisKinematicVariables,
        const IndexType PointNumber,
        const GeometryType::IntegrationMethod& rIntegrationMethod) override;

    void SetConstitutiveVariables(
        KinematicVariables& rThisKinematicVariables,
        ConstitutiveVariables& rThisConstitutiveVariables,
        ConstitutiveLaw::Parameters& rValues,
        const IndexType PointNumber,
        const GeometryType::IntegrationPointsArrayType& IntegrationPoints) override;

    double GetIntegrationWeight(
        const GeometryType::IntegrationPointsArrayType& rThisIntegrationPoints,
        const IndexType PointNumber,
        const double detJ) const override;

private:
    using Tensor = BoundedMatrix<double, 3, 3>;

    /// Real kinematics of one integration point
    struct PointData
    {
        Tensor F;                           /// Or the displacement gradient with small strains
        double Volume;                      /// ln J, or the trace of the strain
        double Radius = 1.0;
        array_1d<double, 8> LinearFunctions;
        double Pressure = 0.0, VolumetricStrain = 0.0;
    };

    bool IsAxisymmetric() const { return GetGeometry().WorkingSpaceDimension() == 2 && mConstitutiveLawVector[0]->GetStrainSize() == 4; }

    /// n: the directions that share the volumetric strain
    IndexType GetVolumetricDimension() const { return GetGeometry().WorkingSpaceDimension() == 2 && !IsAxisymmetric() ? 2 : 3; }

    SizeType GetNumberOfCorners() const;

    SizeType GetLocalSize() const { return GetGeometry().size() * GetGeometry().WorkingSpaceDimension() + 2 * GetNumberOfCorners(); }

    void CalculatePointData(PointData& rData, const KinematicVariables& rKinematicVariables, const array_1d<double, 3>& rLocalCoordinates) const;

    /// Linear shape functions of the corner nodes
    void CalculateLinearFunctions(array_1d<double, 8>& rFunctions, const array_1d<double, 3>& rLocalCoordinates) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseSolidElement)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseSolidElement)
    }
};

} // namespace Kratos
