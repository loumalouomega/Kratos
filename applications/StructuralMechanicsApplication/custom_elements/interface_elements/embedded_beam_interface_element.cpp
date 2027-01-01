//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//


// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/interface_elements/embedded_beam_interface_element.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template<std::size_t TDimension, std::size_t TNumberOfNodes>
template<class TFunction>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::ForEachNode(TFunction&& rFunction) const
{
    std::size_t index = 0;
    for (const auto& r_node : GetGeometry()) rFunction(index++, r_node, -1.0 / TNumberOfNodes);
    for (std::size_t i = 0; i < mHostNodes.size(); ++i) rFunction(index++, mHostNodes[i], mHostFactors[i]);
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
template<class TFunction>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CallLaw(
    PointResponse& rPoint,
    const ProcessInfo& rCurrentProcessInfo,
    const bool ComputeTangent,
    TFunction&& rFunction) const
{
    KRATOS_ERROR_IF(mHostNodes.size() == 0) << "The element " << this->Id() << " does not know the solids around it. Use EmbeddedEntityUtility.LinkBeamInterfaces before the analysis." << std::endl;
    rPoint.Axes = GetInterfaceAxes();
    const array_1d<double, 3> displacement = CalculateRelativeDisplacement() - mReference;
    for (std::size_t i = 0; i < TDimension; ++i) {
        rPoint.Strain[i] = 0.0;
        for (std::size_t k = 0; k < TDimension; ++k) rPoint.Strain[i] += rPoint.Axes(i, k) * displacement[k];
    }
    ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, ComputeTangent);
    values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    values.SetStrainVector(rPoint.Strain);
    values.SetStressVector(rPoint.Stress);
    values.SetConstitutiveMatrix(rPoint.Tangent);
    values.SetShapeFunctionsValues(rPoint.ShapeFunctions);
    rFunction(*mpConstitutiveLaw, values);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
array_1d<double, 3> EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::GetInterfaceCentre() const
{
    array_1d<double, 3> centre = ZeroVector(3);
    for (const auto& r_node : GetGeometry()) noalias(centre) += r_node.GetInitialPosition().Coordinates() / TNumberOfNodes;
    return centre;
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
double EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::GetWeight() const
{
    if constexpr (TNumberOfNodes == 1) return 1.0;
    else return norm_2(GetGeometry()[1].GetInitialPosition().Coordinates() - GetGeometry()[0].GetInitialPosition().Coordinates());
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
BoundedMatrix<double, 3, 3> EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::GetInterfaceAxes() const
{
    array_1d<double, 3> axis, lateral, other;
    if constexpr (TNumberOfNodes == 1) noalias(axis) = this->GetValue(LOCAL_AXIS_1);
    else noalias(axis) = GetGeometry()[1].GetInitialPosition().Coordinates() - GetGeometry()[0].GetInitialPosition().Coordinates();
    axis /= norm_2(axis);
    if constexpr (TDimension == 2) {
        lateral[0] = -axis[1]; lateral[1] = axis[0]; lateral[2] = 0.0;
        noalias(other) = ZeroVector(3);
        other[2] = 1.0;
    } else {
        // The law is isotropic in the lateral plane, so any direction is valid
        array_1d<double, 3> reference = ZeroVector(3);
        reference[std::abs(axis[2]) < 0.9 ? 2 : 0] = 1.0;
        MathUtils<double>::CrossProduct(lateral, reference, axis);
        lateral /= norm_2(lateral);
        MathUtils<double>::CrossProduct(other, axis, lateral);
    }
    BoundedMatrix<double, 3, 3> axes;
    for (std::size_t k = 0; k < 3; ++k) {
        axes(0, k) = axis[k];
        axes(1, k) = lateral[k];
        axes(2, k) = other[k];
    }
    return axes;
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::SetHostNodes(
    const std::vector<Node::Pointer>& rNodes,
    const Vector& rFactors)
{
    KRATOS_ERROR_IF(rNodes.size() != rFactors.size()) << "There are " << rNodes.size() << " nodes and " << rFactors.size() << " factors." << std::endl;
    mHostNodes.clear();
    for (const auto& rp_node : rNodes) mHostNodes.push_back(rp_node);
    mHostFactors = rFactors;
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
array_1d<double, 3> EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateRelativeDisplacement() const
{
    array_1d<double, 3> displacement = ZeroVector(3);
    ForEachNode([&](const std::size_t, const Node& rNode, const double Factor) { noalias(displacement) += Factor * rNode.FastGetSolutionStepValue(DISPLACEMENT); });
    return displacement;
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::ResetReference()
{
    noalias(mReference) = CalculateRelativeDisplacement();
    if (mpConstitutiveLaw) mpConstitutiveLaw->ResetMaterial(GetProperties(), GetGeometry(), Vector(ScalarVector(TNumberOfNodes, 1.0 / TNumberOfNodes)));
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (rCurrentProcessInfo[IS_RESTARTED]) return;
    KRATOS_ERROR_IF(GetProperties()[CONSTITUTIVE_LAW] == nullptr) << "A constitutive law needs to be specified for the element with ID " << this->Id() << std::endl;
    mpConstitutiveLaw = GetProperties()[CONSTITUTIVE_LAW]->Clone();
    mpConstitutiveLaw->InitializeMaterial(GetProperties(), GetGeometry(), Vector(ScalarVector(TNumberOfNodes, 1.0 / TNumberOfNodes)));

    KRATOS_CATCH("")
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    if (!mpConstitutiveLaw->RequiresInitializeMaterialResponse()) return;
    PointResponse point;
    CallLaw(point, rCurrentProcessInfo, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.InitializeMaterialResponseCauchy(rValues); });
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    if (!mpConstitutiveLaw->RequiresFinalizeMaterialResponse()) return;
    PointResponse point;
    CallLaw(point, rCurrentProcessInfo, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.FinalizeMaterialResponseCauchy(rValues); });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    rElementalDofList.resize(GetSystemSize());
    ForEachNode([&](const std::size_t Index, const Node& rNode, const double) {
        rElementalDofList[Index * TDimension] = rNode.pGetDof(DISPLACEMENT_X);
        rElementalDofList[Index * TDimension + 1] = rNode.pGetDof(DISPLACEMENT_Y);
        if constexpr (TDimension == 3) rElementalDofList[Index * TDimension + 2] = rNode.pGetDof(DISPLACEMENT_Z);
    });
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    rResult.resize(GetSystemSize());
    ForEachNode([&](const std::size_t Index, const Node& rNode, const double) {
        const auto position = rNode.GetDofPosition(DISPLACEMENT_X);
        rResult[Index * TDimension] = rNode.GetDof(DISPLACEMENT_X, position).EquationId();
        rResult[Index * TDimension + 1] = rNode.GetDof(DISPLACEMENT_Y, position + 1).EquationId();
        if constexpr (TDimension == 3) rResult[Index * TDimension + 2] = rNode.GetDof(DISPLACEMENT_Z, position + 2).EquationId();
    });
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::GetValuesVector(Vector& rValues, int Step) const
{
    if (rValues.size() != GetSystemSize()) rValues.resize(GetSystemSize(), false);
    ForEachNode([&](const std::size_t Index, const Node& rNode, const double) {
        const auto& r_displacement = rNode.FastGetSolutionStepValue(DISPLACEMENT, Step);
        for (std::size_t k = 0; k < TDimension; ++k) rValues[Index * TDimension + k] = r_displacement[k];
    });
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateAll(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    PointResponse point;
    CallLaw(point, rCurrentProcessInfo, pLeftHandSideMatrix != nullptr, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.CalculateMaterialResponseCauchy(rValues); });

    const std::size_t size = GetSystemSize();
    const double weight = GetWeight();
    Vector factors(size / TDimension);
    ForEachNode([&](const std::size_t Index, const Node&, const double Factor) { factors[Index] = Factor; });
    if (pRightHandSideVector) {
        if (pRightHandSideVector->size() != size) pRightHandSideVector->resize(size, false);
        for (std::size_t k = 0; k < TDimension; ++k) {
            double force = 0.0;
            for (std::size_t i = 0; i < TDimension; ++i) force += weight * point.Axes(i, k) * point.Stress[i];
            for (std::size_t a = 0; a < factors.size(); ++a) (*pRightHandSideVector)[a * TDimension + k] = -factors[a] * force;
        }
    }
    if (pLeftHandSideMatrix) {
        if (pLeftHandSideMatrix->size1() != size || pLeftHandSideMatrix->size2() != size) pLeftHandSideMatrix->resize(size, size, false);
        for (std::size_t k = 0; k < TDimension; ++k) {
            for (std::size_t l = 0; l < TDimension; ++l) {
                double stiffness = 0.0;
                for (std::size_t i = 0; i < TDimension; ++i) {
                    for (std::size_t j = 0; j < TDimension; ++j) stiffness += weight * point.Axes(i, k) * point.Tangent(i, j) * point.Axes(j, l);
                }
                for (std::size_t a = 0; a < factors.size(); ++a) {
                    for (std::size_t b = 0; b < factors.size(); ++b) (*pLeftHandSideMatrix)(a * TDimension + k, b * TDimension + l) = factors[a] * factors[b] * stiffness;
                }
            }
        }
    }

    KRATOS_CATCH("")
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(1, 0.0);
    if (rVariable == INTEGRATION_WEIGHT) rOutput[0] = GetWeight();
    else if (mpConstitutiveLaw->Has(rVariable)) mpConstitutiveLaw->GetValue(rVariable, rOutput[0]);
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(1, ZeroVector(3));
    const std::size_t axis = rVariable == LOCAL_AXIS_1 ? 0 : rVariable == LOCAL_AXIS_2 ? 1 : rVariable == LOCAL_AXIS_3 ? 2 : 3;
    if (axis < 3) {
        noalias(rOutput[0]) = row(GetInterfaceAxes(), axis);
    } else if (rVariable == INTEGRATION_COORDINATES) {
        for (const auto& r_node : GetGeometry()) noalias(rOutput[0]) += r_node.Coordinates() / TNumberOfNodes;
    } else if (rVariable == FORCE) {
        PointResponse point;
        CallLaw(point, rCurrentProcessInfo, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.CalculateMaterialResponseCauchy(rValues); });
        for (std::size_t i = 0; i < TDimension; ++i) noalias(rOutput[0]) += GetWeight() * point.Stress[i] * row(point.Axes, i);
    }
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.resize(1);
    if (rVariable == STRAIN || rVariable == CAUCHY_STRESS_VECTOR) {
        PointResponse point;
        CallLaw(point, rCurrentProcessInfo, false, [](ConstitutiveLaw& rLaw, ConstitutiveLaw::Parameters& rValues) { rLaw.CalculateMaterialResponseCauchy(rValues); });
        rOutput[0] = rVariable == STRAIN ? point.Strain : point.Stress;
    } else if (mpConstitutiveLaw->Has(rVariable)) {
        mpConstitutiveLaw->GetValue(rVariable, rOutput[0]);
    }
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == CONSTITUTIVE_LAW) rOutput.assign(1, mpConstitutiveLaw);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
int EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mHostNodes.size() == 0) << "The element " << this->Id() << " does not know the solids around it. Use EmbeddedEntityUtility.LinkBeamInterfaces before the analysis." << std::endl;
    ForEachNode([&](const std::size_t, const Node& rNode, const double) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, rNode)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, rNode)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, rNode)
        if constexpr (TDimension == 3) KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Z, rNode)
    });
    if constexpr (TNumberOfNodes == 1) {
        KRATOS_ERROR_IF_NOT(this->Has(LOCAL_AXIS_1) && norm_2(this->GetValue(LOCAL_AXIS_1)) > 0.0) << "The element " << this->Id() << " needs LOCAL_AXIS_1, the outward direction of the beam." << std::endl;
    } else {
        KRATOS_ERROR_IF_NOT(GetWeight() > 0.0) << "The element " << this->Id() << " does not have length." << std::endl;
    }
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW)) << "Constitutive law not provided for property " << r_properties.Id() << std::endl;
    const auto& rp_law = r_properties[CONSTITUTIVE_LAW];
    KRATOS_ERROR_IF(rp_law->GetStrainSize() != TDimension) << "The element " << this->Id() << " needs an interface law with " << TDimension << " components, and the one of the properties " << r_properties.Id() << " has " << rp_law->GetStrainSize() << "." << std::endl;
    return rp_law->Check(r_properties, GetGeometry(), rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
const Parameters EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::GetSpecifications() const
{
    Parameters specifications(R"({
        "time_integration"           : ["static","implicit"],
        "framework"                  : "lagrangian",
        "symmetric_lhs"              : true,
        "positive_definite_lhs"      : true,
        "output"                     : {
            "gauss_point"            : ["INTEGRATION_WEIGHT","STRAIN","CAUCHY_STRESS_VECTOR","FORCE","LOCAL_AXIS_1","LOCAL_AXIS_2","LOCAL_AXIS_3","INTEGRATION_COORDINATES"],
            "nodal_historical"       : ["DISPLACEMENT"],
            "nodal_non_historical"   : [],
            "entity"                 : []
        },
        "required_variables"         : ["DISPLACEMENT"],
        "required_dofs"              : [],
        "flags_used"                 : [],
        "compatible_geometries"      : [],
        "element_integrates_in_time" : false,
        "compatible_constitutive_laws": {
            "type"        : ["PileShaftInterface", "PileTipInterface", "LinearCohesive"],
            "dimension"   : [],
            "strain_size" : []
        },
        "required_polynomial_degree_of_geometry" : 1,
        "documentation"   : "Connection of a beam with the solids where it is embedded, whose meshes do not match"
    })");
    std::vector<std::string> dofs = {"DISPLACEMENT_X", "DISPLACEMENT_Y"};
    if constexpr (TDimension == 3) dofs.push_back("DISPLACEMENT_Z");
    specifications["required_dofs"].SetStringArray(dofs);
    const std::string dimension = TDimension == 2 ? "2D" : "3D";
    specifications["compatible_geometries"].SetStringArray({(TNumberOfNodes == 1 ? "Point" : "Line") + dimension + (TNumberOfNodes == 1 ? "" : "2")});
    specifications["compatible_constitutive_laws"]["dimension"].SetStringArray({dimension});
    specifications["compatible_constitutive_laws"]["strain_size"].Append(static_cast<int>(TDimension));
    return specifications;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("ConstitutiveLaw", mpConstitutiveLaw);
    rSerializer.save("HostNodes", mHostNodes);
    rSerializer.save("HostFactors", mHostFactors);
    rSerializer.save("Reference", mReference);
}

template<std::size_t TDimension, std::size_t TNumberOfNodes>
void EmbeddedBeamInterfaceElement<TDimension, TNumberOfNodes>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("ConstitutiveLaw", mpConstitutiveLaw);
    rSerializer.load("HostNodes", mHostNodes);
    rSerializer.load("HostFactors", mHostFactors);
    rSerializer.load("Reference", mReference);
}

template class EmbeddedBeamInterfaceElement<2, 1>;
template class EmbeddedBeamInterfaceElement<2, 2>;
template class EmbeddedBeamInterfaceElement<3, 1>;
template class EmbeddedBeamInterfaceElement<3, 2>;

} // namespace Kratos
