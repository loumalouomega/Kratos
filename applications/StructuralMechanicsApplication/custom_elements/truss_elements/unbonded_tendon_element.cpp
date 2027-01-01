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
#include "includes/variables.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/truss_elements/unbonded_tendon_element.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<std::size_t TDimension>
struct UnbondedTendonElement<TDimension>::PointResponse
{
    double Length = 0.0, Angle = 0.0;
    std::array<double, 3> Tangent{};                            /// In the centre
    std::array<std::size_t, 2> Nodes;                           /// The ends of the half
    array_1d<double, SystemSize> Strain = ZeroVector(SystemSize); /// Derivatives of the strain
    double Force, ForceTangent;                                 /// Of the tendon, and its derivative with respect to the strain
    double SheathStiffness, FrictionFactor;
    std::array<double, 2> Friction, FrictionSlip;               /// In the nodes
    std::array<bool, 2> IsSliding;
    Vector StrainVector = ZeroVector(1), StressVector = ZeroVector(1);
    Matrix ConstitutiveMatrix = ZeroMatrix(1, 1);
};

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
Element::Pointer UnbondedTendonElement<TDimension>::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes) const
{
    auto p_element = Kratos::make_intrusive<UnbondedTendonElement>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_element->SetData(this->GetData());
    p_element->Set(Flags(*this));
    for (const auto& rp_law : mConstitutiveLaws) p_element->mConstitutiveLaws.push_back(rp_law->Clone());
    p_element->mFrictionSlip = mFrictionSlip;
    return p_element;
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (rCurrentProcessInfo[IS_RESTARTED]) return;
    const auto& r_properties = GetProperties();
    mConstitutiveLaws.clear();
    for (std::size_t i = 0; i < NumberOfPoints; ++i) {
        mConstitutiveLaws.push_back(r_properties[CONSTITUTIVE_LAW]->Clone());
        mConstitutiveLaws[i]->InitializeMaterial(r_properties, GetGeometry(), Vector(ZeroVector(NumberOfNodes)));
    }
    mFrictionSlip.fill(0.0);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    rElementalDofList.clear();
    rElementalDofList.reserve(SystemSize);
    for (const auto& r_node : GetGeometry()) {
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        if constexpr (TDimension == 3) rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
        rElementalDofList.push_back(r_node.pGetDof(TENDON_SLIP));
    }
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(SystemSize);
    for (std::size_t i = 0; i < SystemSize; ++i) rResult[i] = dofs[i]->EquationId();
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::GetValuesVector(Vector& rValues, int Step) const
{
    if (rValues.size() != SystemSize) rValues.resize(SystemSize, false);
    const auto& r_geometry = GetGeometry();
    for (std::size_t i = 0; i < NumberOfNodes; ++i) {
        const auto& r_displacement = r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT, Step);
        for (std::size_t k = 0; k < TDimension; ++k) rValues[i * BlockSize + k] = r_displacement[k];
        rValues[i * BlockSize + TDimension] = r_geometry[i].FastGetSolutionStepValue(TENDON_SLIP, Step);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculatePoint(
    PointResponse& rPoint,
    const std::size_t PointNumber,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();

    // The half, with the nodes 0-2 or 2-1, and two Gauss points in it for the average of the strain
    rPoint.Nodes = PointNumber == 0 ? std::array<std::size_t, 2>{0, 2} : std::array<std::size_t, 2>{2, 1};
    const double centre = PointNumber == 0 ? -0.5 : 0.5;
    const auto calculate_gradient = [&](const double Xi, std::array<double, 3>& rGradients, array_1d<double, 3>& rFirst) {
        rGradients = {Xi - 0.5, Xi + 0.5, -2.0 * Xi};
        noalias(rFirst) = ZeroVector(3);
        for (std::size_t i = 0; i < NumberOfNodes; ++i) noalias(rFirst) += rGradients[i] * r_geometry[i].GetInitialPosition().Coordinates();
    };
    std::array<double, 3> gradients;
    array_1d<double, 3> first, cross;
    const array_1d<double, 3> second = r_geometry[0].GetInitialPosition().Coordinates() + r_geometry[1].GetInitialPosition().Coordinates() - 2.0 * r_geometry[2].GetInitialPosition().Coordinates();
    for (const double sign : {-1.0, 1.0}) {
        calculate_gradient(centre + 0.5 * sign / std::sqrt(3.0), gradients, first);
        const double jacobian = norm_2(first);
        constexpr double weight = 0.5;
        rPoint.Length += weight * jacobian;
        MathUtils<double>::CrossProduct(cross, first, second);
        rPoint.Angle += weight * norm_2(cross) / (jacobian * jacobian);
        for (std::size_t i = 0; i < NumberOfNodes; ++i) {
            for (std::size_t k = 0; k < TDimension; ++k) rPoint.Strain[i * BlockSize + k] += weight * gradients[i] * first[k] / jacobian;
        }
    }
    rPoint.Strain /= rPoint.Length;
    rPoint.Strain[rPoint.Nodes[0] * BlockSize + TDimension] = -1.0 / rPoint.Length;
    rPoint.Strain[rPoint.Nodes[1] * BlockSize + TDimension] = 1.0 / rPoint.Length;
    calculate_gradient(centre, gradients, first);
    for (std::size_t k = 0; k < 3; ++k) rPoint.Tangent[k] = first[k] / norm_2(first);

    // The material
    Vector values_vector;
    GetValuesVector(values_vector);
    const double strain = inner_prod(rPoint.Strain, values_vector);
    ConstitutiveLaw::Parameters values(r_geometry, r_properties, rCurrentProcessInfo);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    rPoint.StrainVector[0] = strain;
    values.SetStrainVector(rPoint.StrainVector);
    values.SetStressVector(rPoint.StressVector);
    values.SetConstitutiveMatrix(rPoint.ConstitutiveMatrix);
    mConstitutiveLaws[PointNumber]->CalculateMaterialResponsePK2(values);
    rPoint.StrainVector[0] = strain; // Some laws subtract the initial strain in this vector
    const double area = r_properties[CROSS_AREA];
    rPoint.Force = area * rPoint.StressVector[0];
    rPoint.ForceTangent = area * rPoint.ConstitutiveMatrix(0, 0);

    // The friction
    rPoint.SheathStiffness = r_properties.Has(TENDON_SHEATH_STIFFNESS) ? r_properties[TENDON_SHEATH_STIFFNESS] : 10.0 * r_properties[YOUNG_MODULUS] * area / (rPoint.Length * rPoint.Length);
    const double friction_coefficient = r_properties.Has(FRICTION_COEFFICIENT) ? r_properties[FRICTION_COEFFICIENT] : 0.0;
    const double wobble_coefficient = r_properties.Has(TENDON_WOBBLE_COEFFICIENT) ? r_properties[TENDON_WOBBLE_COEFFICIENT] : 0.0;
    rPoint.FrictionFactor = friction_coefficient * (rPoint.Angle / rPoint.Length + wobble_coefficient);
    const double limit = rPoint.FrictionFactor * std::max(rPoint.Force, 0.0);
    for (std::size_t i = 0; i < 2; ++i) {
        const double slip = values_vector[rPoint.Nodes[i] * BlockSize + TDimension];
        const double previous_slip = mFrictionSlip[2 * PointNumber + i];
        const double trial = rPoint.SheathStiffness * (slip - previous_slip);
        rPoint.IsSliding[i] = std::abs(trial) >= limit;
        rPoint.Friction[i] = rPoint.IsSliding[i] ? std::copysign(limit, trial) : trial;
        rPoint.FrictionSlip[i] = rPoint.IsSliding[i] ? slip - rPoint.Friction[i] / rPoint.SheathStiffness : previous_slip;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateAll(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    if (pLeftHandSideMatrix) {
        if (pLeftHandSideMatrix->size1() != SystemSize || pLeftHandSideMatrix->size2() != SystemSize) pLeftHandSideMatrix->resize(SystemSize, SystemSize, false);
        noalias(*pLeftHandSideMatrix) = ZeroMatrix(SystemSize, SystemSize);
    }
    if (pRightHandSideVector) {
        if (pRightHandSideVector->size() != SystemSize) pRightHandSideVector->resize(SystemSize, false);
        noalias(*pRightHandSideVector) = ZeroVector(SystemSize);
    }

    for (std::size_t i_point = 0; i_point < NumberOfPoints; ++i_point) {
        PointResponse point;
        CalculatePoint(point, i_point, rCurrentProcessInfo);
        if (pRightHandSideVector) noalias(*pRightHandSideVector) -= point.Length * point.Force * point.Strain;
        if (pLeftHandSideMatrix) noalias(*pLeftHandSideMatrix) += point.Length * point.ForceTangent * outer_prod(point.Strain, point.Strain);
        for (std::size_t i = 0; i < 2; ++i) {
            const std::size_t row = point.Nodes[i] * BlockSize + TDimension;
            if (pRightHandSideVector) (*pRightHandSideVector)[row] -= 0.5 * point.Length * point.Friction[i];
            // Without stiffness in the sliding nodes the matrix is singular, or the iterations diverge, when all the tendon slides with jacks in both ends. The force changes in a length 1 / f, so E A f^2 is small
            // in comparison with the stiffness of the tendon
            const double sliding_stiffness = std::max(1.0e-6 * point.SheathStiffness, std::min(30.0 * point.ForceTangent * std::pow(point.FrictionFactor, 2), point.SheathStiffness));
            if (pLeftHandSideMatrix) (*pLeftHandSideMatrix)(row, row) += 0.5 * point.Length * (point.IsSliding[i] ? sliding_stiffness : point.SheathStiffness);
        }
    }

    if (pRightHandSideVector && this->Has(TENDON_END_FORCES)) {
        const Vector& r_forces = this->GetValue(TENDON_END_FORCES);
        (*pRightHandSideVector)[TDimension] -= r_forces[0];
        (*pRightHandSideVector)[BlockSize + TDimension] += r_forces[1];
    }

    KRATOS_CATCH("")
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    for (std::size_t i = 0; i < NumberOfPoints; ++i) {
        PointResponse point;
        CalculatePoint(point, i, rCurrentProcessInfo);
        for (std::size_t j = 0; j < 2; ++j) mFrictionSlip[2 * i + j] = point.FrictionSlip[j];
        ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
        values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        values.SetStrainVector(point.StrainVector);
        values.SetStressVector(point.StressVector);
        values.SetConstitutiveMatrix(point.ConstitutiveMatrix);
        mConstitutiveLaws[i]->FinalizeMaterialResponsePK2(values);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(NumberOfPoints, 0.0);
    for (std::size_t i = 0; i < NumberOfPoints; ++i) {
        PointResponse point;
        CalculatePoint(point, i, rCurrentProcessInfo);
        if (rVariable == AXIAL_FORCE) rOutput[i] = point.Force;
        else if (rVariable == TENDON_SLIP) rOutput[i] = 0.5 * (GetGeometry()[point.Nodes[0]].FastGetSolutionStepValue(TENDON_SLIP) + GetGeometry()[point.Nodes[1]].FastGetSolutionStepValue(TENDON_SLIP));
        else if (rVariable == TENDON_INTERFACE_FORCE) rOutput[i] = 0.5 * (point.Friction[0] + point.Friction[1]);
        else if (rVariable == INTEGRATION_WEIGHT) rOutput[i] = point.Length;
        else if (mConstitutiveLaws[i]->Has(rVariable)) mConstitutiveLaws[i]->GetValue(rVariable, rOutput[i]);
    }
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(NumberOfPoints, ZeroVector(3));
    for (std::size_t i = 0; i < NumberOfPoints; ++i) {
        PointResponse point;
        CalculatePoint(point, i, rCurrentProcessInfo);
        if (rVariable == INTEGRATION_COORDINATES) {
            const std::array<double, 3> N = {i == 0 ? 0.375 : -0.125, i == 0 ? -0.125 : 0.375, 0.75};
            for (std::size_t j = 0; j < NumberOfNodes; ++j) noalias(rOutput[i]) += N[j] * GetGeometry()[j].Coordinates();
        } else if (rVariable == LOCAL_AXIS_1) {
            std::copy(point.Tangent.begin(), point.Tangent.end(), rOutput[i].begin());
        }
    }
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.resize(NumberOfPoints);
    for (std::size_t i = 0; i < NumberOfPoints; ++i) {
        PointResponse point;
        CalculatePoint(point, i, rCurrentProcessInfo);
        if (rVariable == STRAIN) rOutput[i] = point.StrainVector;
        else if (rVariable == PK2_STRESS_VECTOR || rVariable == CAUCHY_STRESS_VECTOR) rOutput[i] = point.StressVector;
        else if (mConstitutiveLaws[i]->Has(rVariable)) mConstitutiveLaws[i]->GetValue(rVariable, rOutput[i]);
    }
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == CONSTITUTIVE_LAW) rOutput = mConstitutiveLaws;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
int UnbondedTendonElement<TDimension>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    for (std::size_t i = 0; i < NumberOfNodes; ++i) {
        const auto& r_node = GetGeometry()[i];
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(TENDON_SLIP, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_node)
        if constexpr (TDimension == 3) KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, r_node)
        KRATOS_CHECK_DOF_IN_NODE(TENDON_SLIP, r_node)
    }
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(CROSS_AREA) && r_properties[CROSS_AREA] > 0.0) << "CROSS_AREA must be positive in the properties " << r_properties.Id() << "." << std::endl;
    for (const auto p_variable : {&FRICTION_COEFFICIENT, &TENDON_WOBBLE_COEFFICIENT}) {
        KRATOS_ERROR_IF(r_properties.Has(*p_variable) && r_properties[*p_variable] < 0.0) << p_variable->Name() << " must not be negative in the properties " << r_properties.Id() << "." << std::endl;
    }
    KRATOS_ERROR_IF(r_properties.Has(TENDON_SHEATH_STIFFNESS) ? r_properties[TENDON_SHEATH_STIFFNESS] <= 0.0 : !r_properties.Has(YOUNG_MODULUS))
        << "TENDON_SHEATH_STIFFNESS must be positive, or YOUNG_MODULUS must exist, in the properties " << r_properties.Id() << "." << std::endl;
    KRATOS_ERROR_IF(this->Has(TENDON_END_FORCES) && this->GetValue(TENDON_END_FORCES).size() != 2) << "TENDON_END_FORCES must have two values." << std::endl;
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW)) << "Constitutive law not provided for property " << r_properties.Id() << std::endl;
    KRATOS_ERROR_IF(r_properties[CONSTITUTIVE_LAW]->GetStrainSize() != 1) << "The law of the tendon must be uniaxial." << std::endl;
    return r_properties[CONSTITUTIVE_LAW]->Check(r_properties, GetGeometry(), rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template<std::size_t TDimension>
const Parameters UnbondedTendonElement<TDimension>::GetSpecifications() const
{
    Parameters specifications(R"({
        "time_integration"           : ["static"],
        "framework"                  : "lagrangian",
        "symmetric_lhs"              : true,
        "positive_definite_lhs"      : true,
        "output"                     : {
            "gauss_point"            : ["AXIAL_FORCE", "TENDON_SLIP", "TENDON_INTERFACE_FORCE", "STRAIN", "PK2_STRESS_VECTOR"],
            "nodal_historical"       : ["DISPLACEMENT", "TENDON_SLIP"],
            "nodal_non_historical"   : [],
            "entity"                 : []
        },
        "required_variables"         : ["DISPLACEMENT", "TENDON_SLIP"],
        "required_dofs"              : [],
        "flags_used"                 : [],
        "compatible_geometries"      : ["Line2D3", "Line3D3"],
        "element_integrates_in_time" : false,
        "compatible_constitutive_laws": {
            "type"        : ["TrussConstitutiveLaw"],
            "dimension"   : ["3D"],
            "strain_size" : [1]
        },
        "required_polynomial_degree_of_geometry" : 2,
        "documentation"   : "Tendon that slides with friction inside of a sheath"
    })");
    std::vector<std::string> dofs = {"DISPLACEMENT_X", "DISPLACEMENT_Y"};
    if constexpr (TDimension == 3) dofs.push_back("DISPLACEMENT_Z");
    dofs.push_back("TENDON_SLIP");
    specifications["required_dofs"].SetStringArray(dofs);
    return specifications;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("ConstitutiveLaws", mConstitutiveLaws);
    for (const double value : mFrictionSlip) rSerializer.save("FrictionSlip", value);
}

template<std::size_t TDimension>
void UnbondedTendonElement<TDimension>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("ConstitutiveLaws", mConstitutiveLaws);
    for (double& r_value : mFrictionSlip) rSerializer.load("FrictionSlip", r_value);
}

template class UnbondedTendonElement<2>;
template class UnbondedTendonElement<3>;

} // namespace Kratos
