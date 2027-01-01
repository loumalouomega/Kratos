// KRATOS ___ ___  _  ___   __   ___ ___ ___ ___
//       / __/ _ \| \| \ \ / /__|   \_ _| __| __|
//      | (_| (_) | .` |\ V /___| |) | || _|| _|
//       \___\___/|_|\_| \_/    |___/___|_| |_|  APPLICATION
//
//  License: BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// Project includes
#include "includes/element.h"
#include "includes/variables.h"

namespace Kratos
{

/**
 * @class NonlinearHeatElement
 * @ingroup ConvectionDiffusionApplication
 * @brief Nonlinear diffusion with the storage as a function of the unknown: heat with changes of phase, and drying of concrete
 * @details The equation is
 *
 *     d b(u) / dt + v . grad b(u) = div( k(u, T) grad u ) + Q
 *
 * with the unknown, the source and the velocity of the convection diffusion settings, and b and k of NonlinearDiffusionLaw, from the properties of the element (not from the nodes). The velocity is optional.
 *
 * The time derivative is ( b(u_n+1) - b(u_n) ) / dt with a lumped matrix. Therefore the latent heat is not lost with any time step, the sum of the equations is the exact balance of heat, and the temperature does not overshoot. The fluxes use
 * TIME_INTEGRATION_THETA. With changes of phase use 1, and the strategy needs a line search. The conditions are always evaluated at the end of the step.
 *
 * With STATIONARY = 1 in the ProcessInfo there is no time derivative. With a velocity it is the steady state in a frame that moves with a source with the velocity -v. The convection has the streamline upwind (SUPG) stabilisation, without the
 * second derivatives of the unknown, so it is for linear elements.
 *
 * In the axisymmetric version the axis is X and the radius Y, as in the other elements of this application.
 * @tparam TIsAxisymmetric If the element is a solid of revolution
 */
template<bool TIsAxisymmetric>
class KRATOS_API(CONVECTION_DIFFUSION_APPLICATION) NonlinearHeatElement
    : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(NonlinearHeatElement);

    explicit NonlinearHeatElement(
        IndexType NewId = 0,
        GeometryType::Pointer pGeometry = nullptr,
        PropertiesType::Pointer pProperties = nullptr)
        : Element(NewId, pGeometry, pProperties)
    {
    }

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rNodes,
        PropertiesType::Pointer pProperties) const override;

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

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

    using Element::Calculate;

    /// ENTHALPY: the total amount stored in the element
    void Calculate(
        const Variable<double>& rVariable,
        double& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    using Element::CalculateOnIntegrationPoints;

    /// ENTHALPY (the stored amount by unit of volume), CONDUCTIVITY and RELATIVE_HUMIDITY
    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    /// DIFFUSION_FLUX and TEMPERATURE_GRADIENT (the gradient of the unknown)
    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 3>>& rVariable,
        std::vector<array_1d<double, 3>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    GeometryData::IntegrationMethod GetIntegrationMethod() const override;

    std::string Info() const override
    {
        return "NonlinearHeatElement #" + std::to_string(Id());
    }

private:
    void CalculateAll(
        MatrixType* pLeftHandSideMatrix,
        VectorType* pRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) const;

    /// Volume of each integration point, and the one of each node
    void CalculateVolumes(
        Vector& rPointVolumes,
        Vector& rNodalVolumes) const;

    /// The nodal temperature for the laws of drying
    double GetTemperature(
        const Vector& rShapeFunctions,
        const IndexType Step) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
    }
};

} // namespace Kratos
