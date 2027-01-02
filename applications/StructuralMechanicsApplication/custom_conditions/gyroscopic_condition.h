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
#include "includes/variables.h"
#include "custom_conditions/base_load_condition.h"

namespace Kratos
{

/**
 * @class GyroscopicCondition
 * @ingroup StructuralMechanicsApplication
 * @brief Gyroscopic moments of a part that spins around its axis, in the fixed frame: a disc in one node, or a beam with two
 * @details With the angular velocity w (a vector in the axis) and the polar inertia I_p, the change of direction of the angular momentum gives the moment  I_p (t' x w), where t are the small rotations of the axis. So the damping matrix has
 * - I_p [w x], which is skew-symmetric, and the stiffness matrix - I_p [w' x] with the angular acceleration.
 *
 * - With one node (GyroscopicCondition3D1N) it is a disc. MASS_MOMENT_OF_INERTIA, a value of the condition, is I_p. The mass and the inertias of the disc are in other element, for example DiscreteElement3D1N.
 * - With two nodes (GyroscopicCondition3D2N) it is a shaft. The properties are the ones of its beam element. The inertia by unit of length is DENSITY (I22 + I33), or MASS_MOMENT_OF_INERTIA of the condition if it exists. The rotations are
 *   interpolated as in a beam of Timoshenko, with AREA_EFFECTIVE_Y and AREA_EFFECTIVE_Z if the properties have them, and if not as in a beam of Bernoulli.
 *
 * ANGULAR_VELOCITY and ANGULAR_ACCELERATION are not historical values of the condition. In the shaft only their components in the axis of the beam are used.
 *
 * G. Genta, Dynamics of Rotating Systems, 2005. H.D. Nelson, J.M. McVaugh, The dynamics of rotor-bearing systems using finite elements, Journal of Engineering for Industry 98, 1976.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) GyroscopicCondition
    : public BaseLoadCondition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(GyroscopicCondition);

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

    bool HasRotDof() const override { return true; }

    /// The base class only has the displacements, without the rotations
    void GetValuesVector(Vector& rValues, int Step = 0) const override { GetNodalVector(DISPLACEMENT, ROTATION, rValues, Step); }

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override { GetNodalVector(VELOCITY, ANGULAR_VELOCITY, rValues, Step); }

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override { GetNodalVector(ACCELERATION, ANGULAR_ACCELERATION, rValues, Step); }

    /// The strategies for the frequencies and the buckling ask for it
    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        VectorType not_used;
        CalculateAll(rLeftHandSideMatrix, not_used, rCurrentProcessInfo, true, false);
    }

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    std::string Info() const override { return "GyroscopicCondition #" + std::to_string(Id()); }

protected:
    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag) override;

private:
    void GetNodalVector(
        const Variable<array_1d<double, 3>>& rTranslation,
        const Variable<array_1d<double, 3>>& rRotation,
        Vector& rValues,
        const int Step) const
    {
        const auto& r_geometry = GetGeometry();
        if (rValues.size() != 6 * r_geometry.size()) rValues.resize(6 * r_geometry.size(), false);
        for (IndexType i = 0; i < r_geometry.size(); ++i) {
            const auto& r_translation = r_geometry[i].FastGetSolutionStepValue(rTranslation, Step);
            const auto& r_rotation = r_geometry[i].FastGetSolutionStepValue(rRotation, Step);
            for (IndexType k = 0; k < 3; ++k) {
                rValues[6 * i + k] = r_translation[k];
                rValues[6 * i + 3 + k] = r_rotation[k];
            }
        }
    }

    /// Matrix for a rotation vector: the angular velocity or the angular acceleration
    void CalculateGyroscopicMatrix(
        MatrixType& rMatrix,
        const array_1d<double, 3>& rRotation) const;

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
