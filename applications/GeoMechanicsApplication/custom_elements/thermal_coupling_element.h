// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//

#pragma once

#include "custom_elements/U_Pw_base_element.h"

namespace Kratos
{

/**
 * @brief Energy balance of a U-Pw element, and the derivatives of its residual with respect to the temperature
 * @details With the U-Pw element it is a monolithic thermo-hydro-mechanical element. It has the degrees of freedom of both, but it only adds the thermal residual, because the U-Pw element already contains the effects of the temperature on it.
 * The derivatives of the viscosity and the ones of the advection with respect to the water pressure are not in the matrix.
 * The solver geomechanics_U_Pw_T_solver creates these elements. See ThermalCouplingUtilities.
 */
class KRATOS_API(GEO_MECHANICS_APPLICATION) ThermalCouplingElement : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(ThermalCouplingElement);

    explicit ThermalCouplingElement(IndexType NewId = 0) : Element(NewId) {}

    ThermalCouplingElement(IndexType NewId, UPwBaseElement::Pointer pUPwElement);

    void GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "ThermalCouplingElement #" + std::to_string(Id()); }

private:
    UPwBaseElement::Pointer mpUPwElement;
    Element::Pointer        mpThermalElement;

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
