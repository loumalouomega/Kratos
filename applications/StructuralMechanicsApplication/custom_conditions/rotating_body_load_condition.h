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
#include "custom_conditions/base_load_condition.h"

namespace Kratos
{

/**
 * @class RotatingBodyLoadCondition
 * @ingroup StructuralMechanicsApplication
 * @brief Inertia forces of a solid in a frame that rotates, in the current position, with their tangent matrix
 * @details The force per unit of mass is (w . w) r - (w . r) w - a x r, where r is the vector from the center to the current position, w the angular velocity and a the angular acceleration.
 * It changes with the displacements, so the tangent has -rho N^T N ((w . w) I - w w^T - [a]). This matrix reduces the stiffness, and makes it singular in the critical speed.
 *
 * It has the geometry of a solid element, in 2D or 3D, and takes DENSITY and THICKNESS from the same properties. ANGULAR_VELOCITY, ANGULAR_ACCELERATION and ROTATION_CENTER are not historical
 * values of the condition. RotatingBodyLoadUtility creates the conditions and sets the values.
 *
 * The damping matrix has the Coriolis forces, 2 rho N^T [w x] N. It is skew-symmetric, as they do not work, and it is only used if the body moves in the rotating frame.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) RotatingBodyLoadCondition
    : public BaseLoadCondition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(RotatingBodyLoadCondition);

    using BaseLoadCondition::BaseLoadCondition;

    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& rNodes,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties) const override;

    Condition::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rNodes) const override;

    bool HasRotDof() const override { return false; }

    /// The strategies for the frequencies and the buckling ask for it
    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        VectorType not_used;
        CalculateAll(rLeftHandSideMatrix, not_used, rCurrentProcessInfo, true, false);
    }

    /// Coriolis forces
    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "RotatingBodyLoadCondition #" + std::to_string(Id()); }

protected:
    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag) override;

private:
    friend class Serializer;

    void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseLoadCondition)
    }

    void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseLoadCondition)
    }
};

} // namespace Kratos
