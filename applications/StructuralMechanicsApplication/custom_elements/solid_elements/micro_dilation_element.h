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
 * @class MicroDilationElement
 * @ingroup StructuralMechanicsApplication
 * @brief Regularisation of the shear bands of dilatant soils and rocks, with a stiffness for the gradient of the volumetric strain
 * @details It has no material: it goes in the same nodes as the solid element, of second order, which keeps its law. Any element with DISPLACEMENT can be used, also the ones with pressure of water. In the corner nodes there are two more fields,
 * chi (NONLOCAL_VARIABLE), which is the volumetric strain, and its multiplier l (NONLOCAL_MULTIPLIER):
 *
 *     integral [ c grad(chi) . grad(dchi) - p (tr(de) - dchi) + (chi - tr(e)) dl ] dV,    p = l + r (chi - tr(e))
 *
 * - c is GRADIENT_COEFFICIENT, a force. In the notation with the modulus a1 of Fernandes et al. it is 3 a1 in plane strain and 4 a1 in 3D. micro_dilation.py gives its value from the width of band wanted and the tangent of the law.
 * - r is NONLOCAL_PENALTY, a stress, 0 by default. The solution hardly changes with it. It helps the solver with softening.
 * - It adds the stress -p I to the one of the law. In the boundaries there is no double force unless chi is fixed.
 * - The elements must be a sixth of the band, or less.
 * - There is no regularisation if the material in the band does not change its volume.
 * - The values NONLOCAL_VARIABLE and NONLOCAL_MULTIPLIER of the data of the nodes (not historical) are the ones at the start of the analysis, for the solvers that put the displacements to zero in each stage.
 *
 * R. Fernandes, C. Chavant, R. Chambon, A simplified second gradient model for dilatant materials: theory and numerical implementation, IJSS 45, 2008.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) MicroDilationElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(MicroDilationElement);

    MicroDilationElement() = default;

    MicroDilationElement(IndexType NewId, GeometryType::Pointer pGeometry) : Element(NewId, pGeometry) {}

    MicroDilationElement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(IndexType NewId, NodesArrayType const& rNodes, PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<MicroDilationElement>(NewId, GetGeometry().Create(rNodes), pProperties);
    }

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<MicroDilationElement>(NewId, pGeometry, pProperties);
    }

    Element::Pointer Clone(IndexType NewId, NodesArrayType const& rNodes) const override;

    /// Three points in the triangles, 2 x 2 (x 2) in the others but the ones with nodes in their center
    IntegrationMethod GetIntegrationMethod() const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    /// NONLOCAL_VARIABLE: chi. VOLUMETRIC_STRAIN: tr(e). NONLOCAL_MULTIPLIER: p
    void CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    const Parameters GetSpecifications() const override;

    std::string Info() const override { return "MicroDilationElement #" + std::to_string(Id()); }

    void PrintInfo(std::ostream& rOStream) const override { rOStream << Info(); }

private:
    struct PointData
    {
        Matrix DN_DX;               /// Of the displacements
        Vector Functions;           /// Of the corners
        Matrix Gradients;           /// Of the corners
        double Weight, Chi, Multiplier, Volume, Pressure;
        array_1d<double, 3> Gradient;
    };

    void CalculatePointData(const IndexType PointNumber, PointData& rData) const;

    void CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector) const;

    SizeType GetLocalSize() const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    }
};

} // namespace Kratos
