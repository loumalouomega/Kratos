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
#pragma once

// System includes

// External includes

// Project includes

// Application includes
#include "custom_conditions/paired_condition.h"

namespace Kratos
{

/**
 * @class ThermalContactCondition
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Heat between two surfaces that are in contact or near, with different meshes
 * @details The heat from the slave side to the master one is q = h (T1 - T2), with the conductance
 *      h = h_0 (p / H)^n + k_g / (g + d) + c (T1^2 + T2^2) (T1 + T2)
 * - contact of the asperities: CONTACT_CONDUCTANCE h_0, CONTACT_HARDNESS H and CONTACT_CONDUCTANCE_EXPONENT n (0.95 by default). Without hardness it is h_0 if the contact is closed. The pressure p is the one of the slave nodes,
 *   CONTACT_PRESSURE, of the last mechanical solution (see ContactInterfaceUtility)
 * - gas: GAP_CONDUCTIVITY k_g, and GAP_MINIMUM_THICKNESS d, the mean thickness with closed contact. The gap g has the offsets and the wear
 * - radiation: CONTACT_RADIATION_COEFFICIENT c, with the temperatures plus CONTACT_TEMPERATURE_OFFSET
 * The heat of the friction, FRICTION_HEAT_FLUX of the slave nodes, enters in both sides: FRICTION_HEAT_FRACTION in the slave one (0.5 by default).
 * The unknown is the one of CONVECTION_DIFFUSION_SETTINGS, or TEMPERATURE. Not for axisymmetric problems.
 * See M.G. Cooper, B.B. Mikic, M.M. Yovanovich, Thermal contact conductance, Int. J. Heat Mass Transfer 12 (1969), and P. Wriggers, Computational contact mechanics, 2006
 * @tparam TDim The dimension
 * @tparam TNumNodes The number of nodes of the slave face
 * @tparam TNumNodesMaster The number of nodes of the master face
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster = TNumNodes>
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) ThermalContactCondition
    : public PairedCondition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION( ThermalContactCondition );

    static constexpr std::size_t SystemSize = TNumNodes + TNumNodesMaster;

    ThermalContactCondition() = default;

    ThermalContactCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
        : PairedCondition(NewId, pGeometry, pProperties) {}

    ThermalContactCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties, GeometryType::Pointer pMasterGeometry)
        : PairedCondition(NewId, pGeometry, pProperties, pMasterGeometry) {}

    Condition::Pointer Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties, GeometryType::Pointer pPairedGeometry) const override;

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(DofsVectorType& rConditionalDofList, const ProcessInfo& rCurrentProcessInfo) const override;

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "ThermalContactCondition"; }

private:
    /// Node of the slave face, and then of the master one
    const Node& GetNode(const IndexType Index) const
    {
        return Index < TNumNodes ? GetParentGeometry()[Index] : GetPairedGeometry()[Index - TNumNodes];
    }

    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, PairedCondition );
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, PairedCondition );
    }
}; // Class ThermalContactCondition

} // namespace Kratos
