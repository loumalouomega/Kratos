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

// Application includes
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/**
 * @class Superelement
 * @ingroup StructuralMechanicsApplication
 * @brief A linear part of a structure reduced to its interface nodes and some generalised coordinates
 * @details It can have any number of nodes. The matrices are in the properties, so the repeated parts share them, and they are created with the Python module "superelement":
 *
 * - DISCRETE_STIFFNESS_MATRIX, and the optional DISCRETE_MASS_MATRIX and DISCRETE_DAMPING_MATRIX.
 * - SUPERELEMENT_DOFS: for each row of the matrices, 6 i + c, where i is the node of the element, and c is 0 to 2 for DISPLACEMENT_X, Y, Z and 3 to 5 for ROTATION_X, Y, Z.
 * - SUPERELEMENT_NUMBER_OF_MODES: the last rows are generalised coordinates and not displacements. They are saved in the DISPLACEMENT of some auxiliary nodes, so the time integration schemes do not need anything else.
 *
 * LOCAL_AXIS_1 and LOCAL_AXIS_2 in the element are the axes of the part, if it is not in its original position. They only rotate the interface nodes, in groups of three components.
 * The forces are SUPERELEMENT_LOAD (in the element, in local axes, with one value for each row), and the inertia of VOLUME_ACCELERATION in the interface nodes: as a rigid motion of the interface gives the one of all the part, the weight is exact.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) Superelement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(Superelement);

    Superelement() = default;

    Superelement(IndexType NewId, GeometryType::Pointer pGeometry) : Element(NewId, pGeometry) {}

    Superelement(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) : Element(NewId, pGeometry, pProperties) {}

    Element::Pointer Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    Element::Pointer Clone(IndexType NewId, NodesArrayType const& rThisNodes) const override;

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    /// STRAIN_ENERGY, KINETIC_ENERGY and EXTERNAL_ENERGY
    void Calculate(const Variable<double>& rVariable, double& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    /// SUPERELEMENT_COORDINATES: the values of the rows in the local axes. With them the part recovers its internal fields
    void Calculate(const Variable<Vector>& rVariable, Vector& rOutput, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "Superelement #" + std::to_string(Id()); }

private:
    using AxesType = BoundedMatrix<double, 3, 3>;

    const Vector& GetDofs() const { return GetProperties()[SUPERELEMENT_DOFS]; }

    IndexType GetNumberOfPhysicalRows() const;

    /// Returns false if they are the global ones. The columns are the local axes
    bool GetLocalAxes(AxesType& rAxes) const;

    void GetNodalVector(const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, Vector& rValues, const int Step) const;

    /// To the local axes, or from them
    void Rotate(Vector& rValues, const bool ToLocal) const;

    void RotateMatrix(Matrix& rMatrix) const;

    /// Product of a matrix in local axes and a vector in global axes, in global axes
    Vector Multiply(const Variable<Matrix>& rVariable, const Vector& rValues) const;

    void CalculateLoad(Vector& rLoad) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override { KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element); }

    void load(Serializer& rSerializer) override { KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element); }
};

} // namespace Kratos
