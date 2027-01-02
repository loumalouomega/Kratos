//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//


// System includes
#include <cmath>

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/nodal_elements/superelement.h"

namespace Kratos
{

Element::Pointer Superelement::Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<Superelement>(NewId, Kratos::make_shared<GeometryType>(rThisNodes), pProperties);
}

Element::Pointer Superelement::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<Superelement>(NewId, pGeometry, pProperties);
}

Element::Pointer Superelement::Clone(IndexType NewId, NodesArrayType const& rThisNodes) const
{
    auto p_new = Kratos::make_intrusive<Superelement>(NewId, Kratos::make_shared<GeometryType>(rThisNodes), pGetProperties());
    p_new->SetData(this->GetData());
    p_new->Set(Flags(*this));
    return p_new;
}

/***********************************************************************************/
/***********************************************************************************/

void Superelement::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    const std::array<const Variable<double>*, 6> variables{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z, &ROTATION_X, &ROTATION_Y, &ROTATION_Z};
    const Vector& r_dofs = GetDofs();
    rElementalDofList.resize(r_dofs.size());
    for (IndexType i = 0; i < r_dofs.size(); ++i) {
        const auto index = static_cast<IndexType>(r_dofs[i]);
        rElementalDofList[i] = GetGeometry()[index / 6].pGetDof(*variables[index % 6]);
    }
}

void Superelement::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (IndexType i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

void Superelement::GetNodalVector(const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, Vector& rValues, const int Step) const
{
    const Vector& r_dofs = GetDofs();
    rValues.resize(r_dofs.size(), false);
    for (IndexType i = 0; i < r_dofs.size(); ++i) {
        const auto index = static_cast<IndexType>(r_dofs[i]);
        rValues[i] = GetGeometry()[index / 6].FastGetSolutionStepValue(index % 6 < 3 ? rTranslation : rRotation, Step)[index % 3];
    }
}

void Superelement::GetValuesVector(Vector& rValues, int Step) const { GetNodalVector(DISPLACEMENT, ROTATION, rValues, Step); }

void Superelement::GetFirstDerivativesVector(Vector& rValues, int Step) const { GetNodalVector(VELOCITY, ANGULAR_VELOCITY, rValues, Step); }

void Superelement::GetSecondDerivativesVector(Vector& rValues, int Step) const { GetNodalVector(ACCELERATION, ANGULAR_ACCELERATION, rValues, Step); }

/***********************************************************************************/
/***********************************************************************************/

Superelement::IndexType Superelement::GetNumberOfPhysicalRows() const
{
    const IndexType size = GetDofs().size();
    return GetProperties().Has(SUPERELEMENT_NUMBER_OF_MODES) ? size - GetProperties()[SUPERELEMENT_NUMBER_OF_MODES] : size;
}

bool Superelement::GetLocalAxes(AxesType& rAxes) const
{
    if (!this->Has(LOCAL_AXIS_1)) return false;
    KRATOS_ERROR_IF_NOT(this->Has(LOCAL_AXIS_2)) << "The " << Info() << " needs LOCAL_AXIS_1 and LOCAL_AXIS_2." << std::endl;
    array_1d<double, 3> first = this->GetValue(LOCAL_AXIS_1), second = this->GetValue(LOCAL_AXIS_2);
    KRATOS_ERROR_IF_NOT(norm_2(first) > 0.0) << "LOCAL_AXIS_1 is zero in the " << Info() << std::endl;
    first /= norm_2(first);
    const double product = inner_prod(first, second), length = norm_2(second);
    second -= product * first;
    KRATOS_ERROR_IF_NOT(norm_2(second) > 1.0e-8 * length) << "LOCAL_AXIS_1 and LOCAL_AXIS_2 are parallel in the " << Info() << std::endl;
    second /= norm_2(second);
    const array_1d<double, 3> third = MathUtils<double>::CrossProduct(first, second);
    for (IndexType i = 0; i < 3; ++i) {
        rAxes(i, 0) = first[i];
        rAxes(i, 1) = second[i];
        rAxes(i, 2) = third[i];
    }
    return true;
}

void Superelement::Rotate(Vector& rValues, const bool ToLocal) const
{
    AxesType axes;
    if (!GetLocalAxes(axes)) return;
    const Vector& r_dofs = GetDofs();
    const IndexType rows = GetNumberOfPhysicalRows();
    IndexType i = 0;
    while (i < rows) {
        // The components of the same triad are consecutive
        const auto triad = static_cast<IndexType>(r_dofs[i]) / 3;
        IndexType end = i;
        while (end < rows && static_cast<IndexType>(r_dofs[end]) / 3 == triad) ++end;
        array_1d<double, 3> old = ZeroVector(3);
        for (IndexType j = i; j < end; ++j) old[static_cast<IndexType>(r_dofs[j]) % 3] = rValues[j];
        for (IndexType j = i; j < end; ++j) {
            const IndexType component = static_cast<IndexType>(r_dofs[j]) % 3;
            rValues[j] = 0.0;
            for (IndexType k = 0; k < 3; ++k) rValues[j] += (ToLocal ? axes(k, component) : axes(component, k)) * old[k];
        }
        i = end;
    }
}

void Superelement::RotateMatrix(Matrix& rMatrix) const
{
    AxesType axes;
    if (!GetLocalAxes(axes)) return;
    Vector values(rMatrix.size1());
    for (IndexType j = 0; j < rMatrix.size2(); ++j) {
        noalias(values) = column(rMatrix, j);
        Rotate(values, false);
        noalias(column(rMatrix, j)) = values;
    }
    for (IndexType i = 0; i < rMatrix.size1(); ++i) {
        noalias(values) = row(rMatrix, i);
        Rotate(values, false);
        noalias(row(rMatrix, i)) = values;
    }
}

Vector Superelement::Multiply(const Variable<Matrix>& rVariable, const Vector& rValues) const
{
    Vector local = rValues;
    Rotate(local, true);
    Vector result = prod(GetProperties()[rVariable], local);
    Rotate(result, false);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

void Superelement::CalculateLoad(Vector& rLoad) const
{
    const Vector& r_dofs = GetDofs();
    rLoad = ZeroVector(r_dofs.size());
    if (this->Has(SUPERELEMENT_LOAD)) {
        const Vector& r_load = this->GetValue(SUPERELEMENT_LOAD);
        KRATOS_ERROR_IF(r_load.size() != r_dofs.size()) << "SUPERELEMENT_LOAD has " << r_load.size() << " values in the " << Info() << ", and it needs " << r_dofs.size() << "." << std::endl;
        noalias(rLoad) = r_load;
        Rotate(rLoad, false);
    }
    if (GetProperties().Has(DISCRETE_MASS_MATRIX) && GetGeometry()[0].SolutionStepsDataHas(VOLUME_ACCELERATION)) {
        Vector acceleration = ZeroVector(r_dofs.size());
        bool has_acceleration = false;
        for (IndexType i = 0; i < GetNumberOfPhysicalRows(); ++i) {
            const auto index = static_cast<IndexType>(r_dofs[i]);
            if (index % 6 < 3) acceleration[i] = GetGeometry()[index / 6].FastGetSolutionStepValue(VOLUME_ACCELERATION)[index % 3];
            has_acceleration = has_acceleration || acceleration[i] != 0.0;
        }
        if (has_acceleration) noalias(rLoad) += Multiply(DISCRETE_MASS_MATRIX, acceleration);
    }
}

void Superelement::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateLeftHandSide(rLeftHandSideMatrix, rCurrentProcessInfo);
    CalculateRightHandSide(rRightHandSideVector, rCurrentProcessInfo);
}

void Superelement::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    rLeftHandSideMatrix = GetProperties()[DISCRETE_STIFFNESS_MATRIX];
    RotateMatrix(rLeftHandSideMatrix);
}

void Superelement::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateLoad(rRightHandSideVector);
    Vector values;
    GetValuesVector(values);
    noalias(rRightHandSideVector) -= Multiply(DISCRETE_STIFFNESS_MATRIX, values);
}

void Superelement::CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    const IndexType size = GetDofs().size();
    if (GetProperties().Has(DISCRETE_MASS_MATRIX)) {
        rMassMatrix = GetProperties()[DISCRETE_MASS_MATRIX];
        RotateMatrix(rMassMatrix);
    } else {
        rMassMatrix = ZeroMatrix(size, size);
    }
}

void Superelement::CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    const IndexType size = GetDofs().size();
    if (GetProperties().Has(DISCRETE_DAMPING_MATRIX)) {
        rDampingMatrix = GetProperties()[DISCRETE_DAMPING_MATRIX];
        RotateMatrix(rDampingMatrix);
    } else {
        rDampingMatrix = ZeroMatrix(size, size);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void Superelement::Calculate(const Variable<double>& rVariable, double& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput = 0.0;
    Vector values;
    if (rVariable == STRAIN_ENERGY) {
        GetValuesVector(values);
        rOutput = 0.5 * inner_prod(values, Multiply(DISCRETE_STIFFNESS_MATRIX, values));
    } else if (rVariable == KINETIC_ENERGY) {
        if (!GetProperties().Has(DISCRETE_MASS_MATRIX)) return;
        GetFirstDerivativesVector(values);
        rOutput = 0.5 * inner_prod(values, Multiply(DISCRETE_MASS_MATRIX, values));
    } else if (rVariable == EXTERNAL_ENERGY) {
        Vector load;
        CalculateLoad(load);
        GetValuesVector(values);
        rOutput = inner_prod(values, load);
    }
}

void Superelement::Calculate(const Variable<Vector>& rVariable, Vector& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == SUPERELEMENT_COORDINATES) {
        GetValuesVector(rOutput);
        Rotate(rOutput, true);
    } else {
        rOutput.resize(0, false);
    }
}

int Superelement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(SUPERELEMENT_DOFS) && r_properties.Has(DISCRETE_STIFFNESS_MATRIX)) << "The " << Info() << " needs SUPERELEMENT_DOFS and DISCRETE_STIFFNESS_MATRIX in its properties." << std::endl;
    const Vector& r_dofs = GetDofs();
    for (const auto* p_variable : {&DISCRETE_STIFFNESS_MATRIX, &DISCRETE_MASS_MATRIX, &DISCRETE_DAMPING_MATRIX}) {
        if (!r_properties.Has(*p_variable)) continue;
        const Matrix& r_matrix = r_properties[*p_variable];
        KRATOS_ERROR_IF(r_matrix.size1() != r_dofs.size() || r_matrix.size2() != r_dofs.size()) << p_variable->Name() << " of the " << Info() << " has the size " << r_matrix.size1() << " x " << r_matrix.size2() << ", and SUPERELEMENT_DOFS has " << r_dofs.size() << " values." << std::endl;
    }
    KRATOS_ERROR_IF(GetNumberOfPhysicalRows() > r_dofs.size()) << "SUPERELEMENT_NUMBER_OF_MODES is larger than the matrices in the " << Info() << std::endl;
    const std::array<const Variable<double>*, 6> variables{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z, &ROTATION_X, &ROTATION_Y, &ROTATION_Z};
    for (const double value : r_dofs) {
        KRATOS_ERROR_IF(value < 0.0 || value >= 6.0 * GetGeometry().size() || value != std::floor(value)) << "Wrong value of SUPERELEMENT_DOFS in the " << Info() << ": " << value << std::endl;
        const auto index = static_cast<IndexType>(value);
        KRATOS_ERROR_IF_NOT(GetGeometry()[index / 6].HasDofFor(*variables[index % 6])) << "The node " << GetGeometry()[index / 6].Id() << " of the " << Info() << " does not have the degree of freedom " << variables[index % 6]->Name() << "." << std::endl;
    }

    // The rotation must not need the components that do not exist
    AxesType axes;
    if (GetLocalAxes(axes)) {
        const IndexType rows = GetNumberOfPhysicalRows();
        for (IndexType i = 0; i < rows; ) {
            const auto triad = static_cast<IndexType>(r_dofs[i]) / 3;
            std::array<bool, 3> has{false, false, false};
            for (; i < rows && static_cast<IndexType>(r_dofs[i]) / 3 == triad; ++i) has[static_cast<IndexType>(r_dofs[i]) % 3] = true;
            for (IndexType k = 0; k < 3; ++k) for (IndexType l = 0; l < 3; ++l) {
                KRATOS_ERROR_IF(has[k] && !has[l] && std::abs(axes(k, l)) + std::abs(axes(l, k)) > 1.0e-10) << "The local axes of the " << Info() << " mix a degree of freedom of the node " << GetGeometry()[triad / 2].Id() << " with other one that does not exist." << std::endl;
            }
        }
    }
    return 0;

    KRATOS_CATCH("")
}

} // namespace Kratos
