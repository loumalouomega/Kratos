// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#include "custom_elements/thermal_coupling_element.h"
#include "includes/serializer.h"

namespace Kratos
{

ThermalCouplingElement::ThermalCouplingElement(IndexType NewId, UPwBaseElement::Pointer pUPwElement)
    : Element(NewId, pUPwElement->pGetGeometry(), pUPwElement->pGetProperties()),
      mpUPwElement(pUPwElement),
      mpThermalElement(pUPwElement->CreateThermalElement(NewId))
{
    KRATOS_ERROR_IF_NOT(mpThermalElement) << "The element " << pUPwElement->Id() << " cannot be coupled with the temperature" << std::endl;
}

void ThermalCouplingElement::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType thermal_dofs;
    mpUPwElement->GetDofList(rElementalDofList, rCurrentProcessInfo);
    mpThermalElement->GetDofList(thermal_dofs, rCurrentProcessInfo);
    rElementalDofList.insert(rElementalDofList.end(), thermal_dofs.begin(), thermal_dofs.end());
}

void ThermalCouplingElement::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    EquationIdVectorType thermal_ids;
    mpUPwElement->EquationIdVector(rResult, rCurrentProcessInfo);
    mpThermalElement->EquationIdVector(thermal_ids, rCurrentProcessInfo);
    rResult.insert(rResult.end(), thermal_ids.begin(), thermal_ids.end());
}

void ThermalCouplingElement::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    Matrix thermal_matrix, coupling_matrix;
    Vector thermal_vector;
    mpThermalElement->CalculateLocalSystem(thermal_matrix, thermal_vector, rCurrentProcessInfo);
    mpUPwElement->CalculateThermalCouplingMatrix(coupling_matrix, rCurrentProcessInfo);
    const auto offset = coupling_matrix.size1(), size = offset + thermal_vector.size();
    rLeftHandSideMatrix  = ZeroMatrix(size, size);
    rRightHandSideVector = ZeroVector(size);
    subrange(rLeftHandSideMatrix, 0, offset, offset, size)    = coupling_matrix;
    subrange(rLeftHandSideMatrix, offset, size, offset, size) = thermal_matrix;
    subrange(rRightHandSideVector, offset, size)              = thermal_vector;

    KRATOS_CATCH("")
}

void ThermalCouplingElement::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    Vector vector;
    CalculateLocalSystem(rLeftHandSideMatrix, vector, rCurrentProcessInfo);
}

void ThermalCouplingElement::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    Matrix matrix;
    CalculateLocalSystem(matrix, rRightHandSideVector, rCurrentProcessInfo);
}

int ThermalCouplingElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    return mpThermalElement->Check(rCurrentProcessInfo); // The U-Pw element is also in the model part
}

void ThermalCouplingElement::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("UPwElement", mpUPwElement);
    rSerializer.save("ThermalElement", mpThermalElement);
}

void ThermalCouplingElement::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    rSerializer.load("UPwElement", mpUPwElement);
    rSerializer.load("ThermalElement", mpThermalElement);
}

} // namespace Kratos
