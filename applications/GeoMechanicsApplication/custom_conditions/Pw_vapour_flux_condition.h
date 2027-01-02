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

// Project includes
#include "includes/serializer.h"

// Application includes
#include "custom_conditions/Pw_condition.h"

namespace Kratos
{

class Serializer;

/**
 * @brief Evaporation in a wall in contact with air, as in a ventilated gallery
 * @details The mass of vapour that leaves by unit of area and time is VAPOUR_TRANSFER_COEFFICIENT (m/s) times the density of saturated vapour at the temperature of the wall, times the difference of relative humidity between the wall (Kelvin's law) and the air (AIR_HUMIDITY of the nodes, in %).
 * It stops when the suction of the ground is in equilibrium with the air. Units of the international system, with temperatures in degrees Celsius.
 * The pressure of saturated vapour is the one of O. Tetens, Uber einige meteorologische Begriffe, Zeitschrift fur Geophysik 6, 1930
 */
template <unsigned int TDim, unsigned int TNumNodes>
class KRATOS_API(GEO_MECHANICS_APPLICATION) PwVapourFluxCondition : public PwCondition<TDim, TNumNodes>
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(PwVapourFluxCondition);

    using IndexType      = std::size_t;
    using PropertiesType = Properties;
    using GeometryType   = Geometry<Node>;
    using NodesArrayType = GeometryType::PointsArrayType;

    PwVapourFluxCondition();

    PwVapourFluxCondition(IndexType NewId, GeometryType::Pointer pGeometry);

    PwVapourFluxCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties);

    Condition::Pointer Create(IndexType               NewId,
                              NodesArrayType const&   ThisNodes,
                              PropertiesType::Pointer pProperties) const override;

    [[nodiscard]] std::string Info() const override;

    void CalculateLeftHandSide(Matrix& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

protected:
    void CalculateAll(Matrix& rLeftHandSideMatrix, Vector& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRHS(Vector& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

private:
    friend Serializer;
    void save(Serializer& rSerializer) const override;
    void load(Serializer& rSerializer) override;

}; // class PwVapourFluxCondition.

} // namespace Kratos.