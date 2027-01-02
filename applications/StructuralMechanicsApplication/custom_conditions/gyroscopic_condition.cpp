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
#include "custom_conditions/gyroscopic_condition.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

Condition::Pointer GyroscopicCondition::Create(
    IndexType NewId,
    NodesArrayType const& rNodes,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<GyroscopicCondition>(NewId, GetGeometry().Create(rNodes), pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

Condition::Pointer GyroscopicCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeometry,
    PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<GyroscopicCondition>(NewId, pGeometry, pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

Condition::Pointer GyroscopicCondition::Clone(
    IndexType NewId,
    NodesArrayType const& rNodes) const
{
    auto p_condition = Create(NewId, rNodes, pGetProperties());
    p_condition->SetData(GetData());
    p_condition->Set(Flags(*this));
    return p_condition;
}

/***********************************************************************************/
/***********************************************************************************/

void GyroscopicCondition::CalculateGyroscopicMatrix(
    MatrixType& rMatrix,
    const array_1d<double, 3>& rRotation) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const SizeType size = 6 * r_geometry.size();
    if (rMatrix.size1() != size || rMatrix.size2() != size) rMatrix.resize(size, size, false);
    noalias(rMatrix) = ZeroMatrix(size, size);

    if (r_geometry.size() == 1) {
        const double inertia = GetValue(MASS_MOMENT_OF_INERTIA);
        // - I_p [w x]
        for (IndexType i = 0; i < 3; ++i) {
            const IndexType j = (i + 1) % 3, k = (i + 2) % 3;
            rMatrix(3 + i, 3 + j) += inertia * rRotation[k];
            rMatrix(3 + i, 3 + k) -= inertia * rRotation[j];
        }
        return;
    }

    array_1d<double, 3> axis = r_geometry[1].GetInitialPosition() - r_geometry[0].GetInitialPosition();
    const double length = norm_2(axis);
    KRATOS_ERROR_IF_NOT(length > 0.0) << "The length of the " << Info() << " is zero." << std::endl;
    axis /= length;
    const auto& r_properties = GetProperties();
    const double inertia = Has(MASS_MOMENT_OF_INERTIA) ? GetValue(MASS_MOMENT_OF_INERTIA) : r_properties[DENSITY] * (r_properties[I22] + r_properties[I33]);
    const double factor = inertia * inner_prod(axis, rRotation);

    // Two directions normal to the axis. The sections are considered equal in both of them, because if not the matrices would change when the shaft turns
    array_1d<double, 3> reference = ZeroVector(3);
    reference[std::abs(axis[0]) < 0.9 ? 0 : 1] = 1.0;
    array_1d<double, 3> second = MathUtils<double>::CrossProduct(axis, reference);
    second /= norm_2(second);
    const array_1d<double, 3> third = MathUtils<double>::CrossProduct(axis, second);

    // 12 E I / (G A_s L^2)
    double shear = 0.0;
    if (r_properties.Has(AREA_EFFECTIVE_Y) && r_properties.Has(AREA_EFFECTIVE_Z) && r_properties[AREA_EFFECTIVE_Y] + r_properties[AREA_EFFECTIVE_Z] > 0.0) {
        shear = 24.0 * (1.0 + r_properties[POISSON_RATIO]) * (r_properties[I22] + r_properties[I33]) / ((r_properties[AREA_EFFECTIVE_Y] + r_properties[AREA_EFFECTIVE_Z]) * length * length);
    }

    // Rotations r_2 and r_3 of the section from the displacements and the rotations of the nodes: r_3 = v_2', r_2 = - v_3'
    Vector first_rotation(12), second_rotation(12);
    constexpr std::array<double, 3> points{-0.774596669241483377, 0.0, 0.774596669241483377}, weights{5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    for (IndexType point = 0; point < 3; ++point) {
        const double x = 0.5 * (1.0 + points[point]);
        const double slope = 6.0 * x * (x - 1.0) / (length * (1.0 + shear));
        const std::array<double, 2> displacement_factors{slope, -slope};
        const std::array<double, 2> rotation_factors{
            (3.0 * x * x - (4.0 + shear) * x + 1.0 + shear) / (1.0 + shear),
            (3.0 * x * x - (2.0 - shear) * x) / (1.0 + shear)};
        for (IndexType node = 0; node < 2; ++node) {
            for (IndexType i = 0; i < 3; ++i) {
                second_rotation[6 * node + i] = displacement_factors[node] * second[i];
                second_rotation[6 * node + 3 + i] = rotation_factors[node] * third[i];
                first_rotation[6 * node + i] = -displacement_factors[node] * third[i];
                first_rotation[6 * node + 3 + i] = rotation_factors[node] * second[i];
            }
        }
        // - I_p [w x] has + I_p w in (2, 3) and - I_p w in (3, 2)
        const double value = factor * 0.5 * length * weights[point];
        noalias(rMatrix) += value * (outer_prod(first_rotation, second_rotation) - outer_prod(second_rotation, first_rotation));
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void GyroscopicCondition::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    CalculateGyroscopicMatrix(rDampingMatrix, GetValue(ANGULAR_VELOCITY));
}

/***********************************************************************************/
/***********************************************************************************/

void GyroscopicCondition::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool CalculateStiffnessMatrixFlag,
    const bool CalculateResidualVectorFlag)
{
    KRATOS_TRY

    Matrix stiffness;
    CalculateGyroscopicMatrix(stiffness, GetValue(ANGULAR_ACCELERATION));
    if (CalculateResidualVectorFlag) {
        Vector displacements;
        GetValuesVector(displacements);
        if (rRightHandSideVector.size() != stiffness.size1()) rRightHandSideVector.resize(stiffness.size1(), false);
        noalias(rRightHandSideVector) = -prod(stiffness, displacements);
    }
    if (CalculateStiffnessMatrixFlag) rLeftHandSideMatrix.swap(stiffness);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int GyroscopicCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    KRATOS_ERROR_IF(r_geometry.size() > 2) << "The " << Info() << " needs one or two nodes." << std::endl;
    for (const auto& r_node : r_geometry) {
        KRATOS_ERROR_IF_NOT(r_node.HasDofFor(ROTATION_X) && r_node.HasDofFor(ROTATION_Y) && r_node.HasDofFor(ROTATION_Z)) << "The node " << r_node.Id() << " of the " << Info() << " does not have rotations." << std::endl;
    }
    if (r_geometry.size() == 1) {
        KRATOS_ERROR_IF_NOT(Has(MASS_MOMENT_OF_INERTIA)) << "The " << Info() << " needs MASS_MOMENT_OF_INERTIA, the polar inertia of the disc." << std::endl;
    } else if (!Has(MASS_MOMENT_OF_INERTIA)) {
        const auto& r_properties = GetProperties();
        KRATOS_ERROR_IF_NOT(r_properties.Has(DENSITY) && r_properties.Has(I22) && r_properties.Has(I33)) << "The " << Info() << " needs DENSITY, I22 and I33 in the properties, or MASS_MOMENT_OF_INERTIA." << std::endl;
        KRATOS_ERROR_IF(std::abs(r_properties[I22] - r_properties[I33]) > 1.0e-6 * (r_properties[I22] + r_properties[I33])) << "The section of the " << Info() << " does not have the same inertia in all the directions. It cannot be in the fixed frame." << std::endl;
    }
    return BaseLoadCondition::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

} // namespace Kratos
