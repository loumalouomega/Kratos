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
#include "includes/condition.h"

namespace Kratos
{

/**
 * @class DryingFace
 * @ingroup ConvectionDiffusionApplication
 * @brief Exchange of water between the surface of the concrete and the air, for NonlinearHeatElement with a law of drying
 * @details The outward flux, in mass by unit of area and time, is one of these:
 *
 *     - with AMBIENT_RELATIVE_HUMIDITY: q = B (h(C) - h_ext), with the sorption curve of the properties of the condition (see NonlinearDiffusionLaw)
 *     - with AMBIENT_WATER_CONTENT: q = B / 2 (C - C_eq) (2 C_0 - C_eq - C) / (C_0 - C_eq)^2, which is zero in the equilibrium with the air and B / 2 with the initial content C_0 = INITIAL_WATER_CONTENT
 *
 * B is DRYING_SURFACE_COEFFICIENT. Without it there is no flux. The state of the air can change with time with the tables (TIME, AMBIENT_RELATIVE_HUMIDITY) or (TIME, AMBIENT_WATER_CONTENT). The flux of the end of the step acts in all the step.
 * @tparam TIsAxisymmetric If it is a surface of revolution, with the axis in X and the radius in Y
 */
template<bool TIsAxisymmetric>
class KRATOS_API(CONVECTION_DIFFUSION_APPLICATION) DryingFace
    : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(DryingFace);

    explicit DryingFace(
        IndexType NewId = 0,
        GeometryType::Pointer pGeometry = nullptr,
        PropertiesType::Pointer pProperties = nullptr)
        : Condition(NewId, pGeometry, pProperties)
    {
    }

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rNodes,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rConditionalDofList,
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

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override
    {
        return "DryingFace #" + std::to_string(Id());
    }

private:
    /// Value of the air in the present time
    double GetAmbientValue(
        const Variable<double>& rVariable,
        const ProcessInfo& rCurrentProcessInfo) const;

    void CalculateAll(
        MatrixType* pLeftHandSideMatrix,
        VectorType* pRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) const;

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    }
};

} // namespace Kratos
