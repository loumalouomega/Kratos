// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//
// System includes

// External includes

// Project includes
#include "includes/checks.h"
#include "includes/convection_diffusion_settings.h"

// Application includes
#include "custom_conditions/thermal_contact_condition.h"
#include "custom_utilities/contact_segment_integration.h"

namespace Kratos
{

namespace
{

const Variable<double>& GetThermalUnknown(const ProcessInfo& rCurrentProcessInfo)
{
    if (rCurrentProcessInfo.Has(CONVECTION_DIFFUSION_SETTINGS)) {
        const auto& rp_settings = rCurrentProcessInfo[CONVECTION_DIFFUSION_SETTINGS];
        if (rp_settings && rp_settings->IsDefinedUnknownVariable()) return rp_settings->GetUnknownVariable();
    }
    return TEMPERATURE;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
Condition::Pointer ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<ThermalContactCondition>(NewId, this->GetParentGeometry().Create(rThisNodes), pProperties);
}

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
Condition::Pointer ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<ThermalContactCondition>(NewId, pGeometry, pProperties);
}

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
Condition::Pointer ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties, GeometryType::Pointer pPairedGeometry) const
{
    return Kratos::make_intrusive<ThermalContactCondition>(NewId, pGeometry, pProperties, pPairedGeometry);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
void ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_unknown = GetThermalUnknown(rCurrentProcessInfo);
    rResult.resize(SystemSize);
    for (IndexType i = 0; i < SystemSize; ++i) rResult[i] = GetNode(i).GetDof(r_unknown).EquationId();
}

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
void ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::GetDofList(DofsVectorType& rConditionalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_unknown = GetThermalUnknown(rCurrentProcessInfo);
    rConditionalDofList.resize(SystemSize);
    for (IndexType i = 0; i < SystemSize; ++i) rConditionalDofList[i] = GetNode(i).pGetDof(r_unknown);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
void ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (rLeftHandSideMatrix.size1() != SystemSize || rLeftHandSideMatrix.size2() != SystemSize) rLeftHandSideMatrix.resize(SystemSize, SystemSize, false);
    if (rRightHandSideVector.size() != SystemSize) rRightHandSideVector.resize(SystemSize, false);
    noalias(rLeftHandSideMatrix) = ZeroMatrix(SystemSize, SystemSize);
    noalias(rRightHandSideVector) = ZeroVector(SystemSize);

    const auto& r_properties = GetProperties();
    const auto get_parameter = [&r_properties](const Variable<double>& rVariable, const double Default) { return r_properties.Has(rVariable) ? r_properties[rVariable] : Default; };
    const double contact_conductance = get_parameter(CONTACT_CONDUCTANCE, 0.0);
    const double hardness = get_parameter(CONTACT_HARDNESS, 0.0);
    const double exponent = get_parameter(CONTACT_CONDUCTANCE_EXPONENT, 0.95);
    const double gas_conductivity = get_parameter(GAP_CONDUCTIVITY, 0.0);
    const double minimum_thickness = get_parameter(GAP_MINIMUM_THICKNESS, 0.0);
    const double radiation = get_parameter(CONTACT_RADIATION_COEFFICIENT, 0.0);
    const double temperature_offset = get_parameter(CONTACT_TEMPERATURE_OFFSET, 0.0);
    const double heat_fraction = get_parameter(FRICTION_HEAT_FRACTION, 0.5);

    const auto& r_slave = GetParentGeometry();
    const auto& r_unknown = GetThermalUnknown(rCurrentProcessInfo);
    array_1d<double, SystemSize> temperatures;
    for (IndexType i = 0; i < SystemSize; ++i) temperatures[i] = GetNode(i).FastGetSolutionStepValue(r_unknown);
    array_1d<double, TNumNodes> pressures, heats;
    for (IndexType i = 0; i < TNumNodes; ++i) {
        const auto& r_node = r_slave[i];
        pressures[i] = r_node.Has(CONTACT_PRESSURE) ? r_node.GetValue(CONTACT_PRESSURE) : 0.0;
        heats[i] = r_node.Has(FRICTION_HEAT_FLUX) ? r_node.GetValue(FRICTION_HEAT_FLUX) : 0.0;
    }

    ContactSegmentIntegration<TDim, TNumNodes, TNumNodesMaster>::ForEachPoint(r_slave, GetPairedGeometry(), [&](const auto& rPoint) {
        double pressure = 0.0, heat = 0.0, slave_temperature = 0.0, master_temperature = 0.0;
        array_1d<double, SystemSize> difference; // Of the temperatures, by the nodal values
        for (IndexType i = 0; i < TNumNodes; ++i) {
            difference[i] = rPoint.SlaveFunctions[i];
            pressure += rPoint.SlaveFunctions[i] * pressures[i];
            heat += rPoint.SlaveFunctions[i] * heats[i];
            slave_temperature += rPoint.SlaveFunctions[i] * temperatures[i];
        }
        for (IndexType i = 0; i < TNumNodesMaster; ++i) {
            difference[TNumNodes + i] = -rPoint.MasterFunctions[i];
            master_temperature += rPoint.MasterFunctions[i] * temperatures[TNumNodes + i];
        }

        double conductance = 0.0;
        if (pressure > 0.0) conductance += hardness > 0.0 ? contact_conductance * std::pow(pressure / hardness, exponent) : contact_conductance;
        if (gas_conductivity > 0.0) {
            const double thickness = std::max(rPoint.Gap, 0.0) + minimum_thickness;
            KRATOS_ERROR_IF_NOT(thickness > 0.0) << "GAP_MINIMUM_THICKNESS of the condition " << Id() << " has to be positive, because the gap is closed." << std::endl;
            conductance += gas_conductivity / thickness;
        }
        double flux = conductance * (slave_temperature - master_temperature);
        double slave_derivative = conductance, master_derivative = conductance;
        if (radiation > 0.0) {
            const double slave_absolute = slave_temperature + temperature_offset, master_absolute = master_temperature + temperature_offset;
            flux += radiation * (std::pow(slave_absolute, 4) - std::pow(master_absolute, 4));
            slave_derivative += 4.0 * radiation * std::pow(slave_absolute, 3);
            master_derivative += 4.0 * radiation * std::pow(master_absolute, 3);
        }

        for (IndexType i = 0; i < SystemSize; ++i) {
            const double friction = heat * (i < TNumNodes ? heat_fraction : heat_fraction - 1.0);
            rRightHandSideVector[i] += rPoint.Weight * difference[i] * (friction - flux);
            for (IndexType j = 0; j < SystemSize; ++j) rLeftHandSideMatrix(i, j) += rPoint.Weight * difference[i] * (j < TNumNodes ? slave_derivative : master_derivative) * difference[j];
        }
    });

    KRATOS_CATCH("")
}

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
void ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    VectorType right_hand_side;
    CalculateLocalSystem(rLeftHandSideMatrix, right_hand_side, rCurrentProcessInfo);
}

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
void ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType left_hand_side;
    CalculateLocalSystem(left_hand_side, rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
int ThermalContactCondition<TDim, TNumNodes, TNumNodesMaster>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_unknown = GetThermalUnknown(rCurrentProcessInfo);
    for (IndexType i = 0; i < SystemSize; ++i) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(r_unknown, GetNode(i))
        KRATOS_ERROR_IF_NOT(GetNode(i).HasDofFor(r_unknown)) << "The node " << GetNode(i).Id() << " of the condition " << Id() << " does not have the degree of freedom " << r_unknown.Name() << "." << std::endl;
    }
    for (const auto* p_variable : {&CONTACT_CONDUCTANCE, &CONTACT_HARDNESS, &GAP_CONDUCTIVITY, &GAP_MINIMUM_THICKNESS, &CONTACT_RADIATION_COEFFICIENT}) {
        KRATOS_ERROR_IF(GetProperties().Has(*p_variable) && GetProperties()[*p_variable] < 0.0) << p_variable->Name() << " of the condition " << Id() << " is negative." << std::endl;
    }
    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template class ThermalContactCondition<2, 2>;
template class ThermalContactCondition<3, 3>;
template class ThermalContactCondition<3, 4>;
template class ThermalContactCondition<3, 3, 4>;
template class ThermalContactCondition<3, 4, 3>;

} // namespace Kratos
