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
#include <array>

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/solid_elements/micro_dilation_element.h"
#include "custom_utilities/corner_interpolation_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

Element::Pointer MicroDilationElement::Clone(IndexType NewId, NodesArrayType const& rNodes) const
{
    auto p_element = Kratos::make_intrusive<MicroDilationElement>(NewId, GetGeometry().Create(rNodes), pGetProperties());
    p_element->SetData(GetData());
    p_element->Set(Flags(*this));
    return p_element;
}

/***********************************************************************************/
/***********************************************************************************/

MicroDilationElement::IntegrationMethod MicroDilationElement::GetIntegrationMethod() const
{
    const SizeType size = GetGeometry().size();
    return size == 9 || size == 27 ? GeometryData::IntegrationMethod::GI_GAUSS_3 : GeometryData::IntegrationMethod::GI_GAUSS_2;
}

/***********************************************************************************/
/***********************************************************************************/

MicroDilationElement::SizeType MicroDilationElement::GetLocalSize() const
{
    return GetGeometry().size() * GetGeometry().WorkingSpaceDimension() + 2 * CornerInterpolationUtilities::GetNumberOfCorners(GetGeometry());
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (IndexType i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_geometry = GetGeometry();
    const std::array<const Variable<double>*, 3> components{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    const SizeType dimension = r_geometry.WorkingSpaceDimension(), number_of_corners = CornerInterpolationUtilities::GetNumberOfCorners(r_geometry);
    rElementalDofList.clear();
    rElementalDofList.reserve(GetLocalSize());
    for (const auto& r_node : r_geometry) for (IndexType i = 0; i < dimension; ++i) rElementalDofList.push_back(r_node.pGetDof(*components[i]));
    for (const auto* p_variable : {&NONLOCAL_VARIABLE, &NONLOCAL_MULTIPLIER}) for (IndexType i = 0; i < number_of_corners; ++i) rElementalDofList.push_back(r_geometry[i].pGetDof(*p_variable));
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::GetValuesVector(Vector& rValues, int Step) const
{
    const auto& r_geometry = GetGeometry();
    const SizeType dimension = r_geometry.WorkingSpaceDimension(), number_of_corners = CornerInterpolationUtilities::GetNumberOfCorners(r_geometry);
    if (rValues.size() != GetLocalSize()) rValues.resize(GetLocalSize(), false);
    IndexType index = 0;
    for (const auto& r_node : r_geometry) for (IndexType i = 0; i < dimension; ++i) rValues[index++] = r_node.FastGetSolutionStepValue(DISPLACEMENT, Step)[i];
    for (const auto* p_variable : {&NONLOCAL_VARIABLE, &NONLOCAL_MULTIPLIER}) for (IndexType i = 0; i < number_of_corners; ++i) rValues[index++] = r_geometry[i].FastGetSolutionStepValue(*p_variable, Step);
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    rValues = ZeroVector(GetLocalSize());
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    rValues = ZeroVector(GetLocalSize());
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::CalculatePointData(const IndexType PointNumber, PointData& rData) const
{
    const Geometry<Node>& r_geometry = GetGeometry();
    const SizeType dimension = r_geometry.WorkingSpaceDimension(), number_of_corners = CornerInterpolationUtilities::GetNumberOfCorners(r_geometry);
    const auto method = GetIntegrationMethod();
    const auto& r_point = r_geometry.IntegrationPoints(method)[PointNumber];
    const Matrix& r_local_gradients = r_geometry.ShapeFunctionsLocalGradients(method)[PointNumber];

    Matrix jacobian = ZeroMatrix(dimension, dimension), inverse;
    for (IndexType node = 0; node < r_geometry.size(); ++node) {
        const auto& r_position = r_geometry[node].GetInitialPosition();
        for (IndexType i = 0; i < dimension; ++i) for (IndexType j = 0; j < dimension; ++j) jacobian(i, j) += r_position[i] * r_local_gradients(node, j);
    }
    double determinant;
    MathUtils<double>::InvertMatrix(jacobian, inverse, determinant);
    KRATOS_ERROR_IF(determinant <= 0.0) << "The " << Info() << " is inverted." << std::endl;
    rData.DN_DX = prod(r_local_gradients, inverse);
    const auto& r_properties = GetProperties();
    rData.Weight = r_point.Weight() * determinant * (dimension == 2 && r_properties.Has(THICKNESS) ? r_properties[THICKNESS] : 1.0);

    CornerInterpolationUtilities::FunctionsType functions;
    CornerInterpolationUtilities::GradientsType gradients;
    CornerInterpolationUtilities::CalculateFunctions(r_geometry, r_point.Coordinates(), functions);
    CornerInterpolationUtilities::CalculateLocalGradients(r_geometry, r_point.Coordinates(), gradients);
    rData.Functions = ZeroVector(number_of_corners);
    rData.Gradients = ZeroMatrix(number_of_corners, dimension);
    rData.Chi = rData.Multiplier = rData.Volume = 0.0;
    rData.Gradient = ZeroVector(3);
    double initial_multiplier = 0.0;
    for (IndexType node = 0; node < number_of_corners; ++node) {
        const Node& r_node = r_geometry[node];
        rData.Functions[node] = functions[node];
        for (IndexType i = 0; i < dimension; ++i) for (IndexType j = 0; j < dimension; ++j) rData.Gradients(node, i) += gradients(node, j) * inverse(j, i);
        const double chi = r_node.FastGetSolutionStepValue(NONLOCAL_VARIABLE), initial_chi = r_node.GetValue(NONLOCAL_VARIABLE);
        rData.Chi += functions[node] * chi;
        rData.Multiplier += functions[node] * r_node.FastGetSolutionStepValue(NONLOCAL_MULTIPLIER);
        initial_multiplier += functions[node] * r_node.GetValue(NONLOCAL_MULTIPLIER);
        for (IndexType i = 0; i < dimension; ++i) rData.Gradient[i] += rData.Gradients(node, i) * (chi + initial_chi);
    }
    for (IndexType node = 0; node < r_geometry.size(); ++node) {
        const auto& r_displacement = r_geometry[node].FastGetSolutionStepValue(DISPLACEMENT);
        for (IndexType i = 0; i < dimension; ++i) rData.Volume += rData.DN_DX(node, i) * r_displacement[i];
    }
    const double penalty = r_properties.Has(NONLOCAL_PENALTY) ? r_properties[NONLOCAL_PENALTY] : 0.0;
    rData.Pressure = initial_multiplier + rData.Multiplier + penalty * (rData.Chi - rData.Volume);
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector) const
{
    KRATOS_TRY

    const Geometry<Node>& r_geometry = GetGeometry();
    const SizeType size = GetLocalSize(), dimension = r_geometry.WorkingSpaceDimension(), displacement_size = r_geometry.size() * dimension;
    const SizeType number_of_corners = CornerInterpolationUtilities::GetNumberOfCorners(r_geometry), number_of_points = r_geometry.IntegrationPointsNumber(GetIntegrationMethod());
    const auto& r_properties = GetProperties();
    const double coefficient = r_properties[GRADIENT_COEFFICIENT], penalty = r_properties.Has(NONLOCAL_PENALTY) ? r_properties[NONLOCAL_PENALTY] : 0.0;
    if (pLeftHandSideMatrix) {
        if (pLeftHandSideMatrix->size1() != size || pLeftHandSideMatrix->size2() != size) pLeftHandSideMatrix->resize(size, size, false);
        noalias(*pLeftHandSideMatrix) = ZeroMatrix(size, size);
    }
    if (pRightHandSideVector) {
        if (pRightHandSideVector->size() != size) pRightHandSideVector->resize(size, false);
        noalias(*pRightHandSideVector) = ZeroVector(size);
    }

    PointData data;
    // Derivatives of chi - tr(e), and of the multiplier, with the dofs
    Vector difference(size), multiplier(size);
    for (IndexType point = 0; point < number_of_points; ++point) {
        CalculatePointData(point, data);
        noalias(difference) = ZeroVector(size);
        noalias(multiplier) = ZeroVector(size);
        for (IndexType node = 0; node < r_geometry.size(); ++node) for (IndexType i = 0; i < dimension; ++i) difference[node * dimension + i] = -data.DN_DX(node, i);
        for (IndexType node = 0; node < number_of_corners; ++node) {
            difference[displacement_size + node] = data.Functions[node];
            multiplier[displacement_size + number_of_corners + node] = data.Functions[node];
        }
        if (pLeftHandSideMatrix) {
            auto& r_matrix = *pLeftHandSideMatrix;
            noalias(r_matrix) += data.Weight * (outer_prod(difference, multiplier) + outer_prod(multiplier, difference) + penalty * outer_prod(difference, difference));
            for (IndexType a = 0; a < number_of_corners; ++a) for (IndexType b = 0; b < number_of_corners; ++b) for (IndexType i = 0; i < dimension; ++i) {
                r_matrix(displacement_size + a, displacement_size + b) += data.Weight * coefficient * data.Gradients(a, i) * data.Gradients(b, i);
            }
        }
        if (pRightHandSideVector) {
            auto& r_vector = *pRightHandSideVector;
            noalias(r_vector) -= data.Weight * (data.Pressure * difference + (data.Chi - data.Volume) * multiplier);
            for (IndexType a = 0; a < number_of_corners; ++a) for (IndexType i = 0; i < dimension; ++i) {
                r_vector[displacement_size + a] -= data.Weight * coefficient * data.Gradients(a, i) * data.Gradient[i];
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector);
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr);
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector);
}

/***********************************************************************************/
/***********************************************************************************/

void MicroDilationElement::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    const SizeType number_of_points = GetGeometry().IntegrationPointsNumber(GetIntegrationMethod());
    rOutput.assign(number_of_points, 0.0);
    if (rVariable != NONLOCAL_VARIABLE && rVariable != VOLUMETRIC_STRAIN && rVariable != NONLOCAL_MULTIPLIER) return;
    PointData data;
    for (IndexType point = 0; point < number_of_points; ++point) {
        CalculatePointData(point, data);
        rOutput[point] = rVariable == NONLOCAL_VARIABLE ? data.Chi : rVariable == VOLUMETRIC_STRAIN ? data.Volume : data.Pressure;
    }
}

/***********************************************************************************/
/***********************************************************************************/

int MicroDilationElement::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != r_geometry.LocalSpaceDimension()) << "The " << Info() << " is not a solid." << std::endl;
    KRATOS_ERROR_IF_NOT(r_properties.Has(GRADIENT_COEFFICIENT) && r_properties[GRADIENT_COEFFICIENT] >= 0.0) << "The " << Info() << " needs GRADIENT_COEFFICIENT, and it cannot be negative." << std::endl;
    KRATOS_ERROR_IF(r_properties.Has(NONLOCAL_PENALTY) && r_properties[NONLOCAL_PENALTY] < 0.0) << "NONLOCAL_PENALTY is negative in the " << Info() << std::endl;
    const SizeType number_of_corners = CornerInterpolationUtilities::GetNumberOfCorners(r_geometry);
    for (const auto& r_node : r_geometry) KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
    for (IndexType i = 0; i < number_of_corners; ++i) {
        for (const auto* p_variable : {&NONLOCAL_VARIABLE, &NONLOCAL_MULTIPLIER}) {
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA((*p_variable), r_geometry[i])
            KRATOS_ERROR_IF_NOT(r_geometry[i].HasDofFor(*p_variable)) << "The node " << r_geometry[i].Id() << " of the " << Info() << " does not have the dof " << p_variable->Name() << std::endl;
        }
    }
    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const Parameters MicroDilationElement::GetSpecifications() const
{
    Parameters specifications(R"({
        "time_integration"           : ["static", "implicit"],
        "framework"                  : "lagrangian",
        "symmetric_lhs"              : true,
        "positive_definite_lhs"      : false,
        "output"                     : {
            "gauss_point"            : ["NONLOCAL_VARIABLE","VOLUMETRIC_STRAIN","NONLOCAL_MULTIPLIER"],
            "nodal_historical"       : ["DISPLACEMENT","NONLOCAL_VARIABLE","NONLOCAL_MULTIPLIER"],
            "nodal_non_historical"   : [],
            "entity"                 : []
        },
        "required_variables"         : ["DISPLACEMENT","NONLOCAL_VARIABLE","NONLOCAL_MULTIPLIER"],
        "required_dofs"              : ["DISPLACEMENT_X","DISPLACEMENT_Y","NONLOCAL_VARIABLE","NONLOCAL_MULTIPLIER"],
        "flags_used"                 : [],
        "compatible_geometries"      : ["Triangle2D6", "Quadrilateral2D8", "Quadrilateral2D9", "Tetrahedra3D10", "Hexahedra3D20", "Hexahedra3D27"],
        "element_integrates_in_time" : false,
        "compatible_constitutive_laws": {"type" : [], "dimension" : [], "strain_size" : []},
        "required_polynomial_degree_of_geometry" : 2,
        "documentation"              : "Stiffness for the gradient of the volumetric strain, in the nodes of a solid element. Small strains."
    })");
    if (GetGeometry().WorkingSpaceDimension() == 3) specifications["required_dofs"].SetStringArray({"DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "NONLOCAL_VARIABLE", "NONLOCAL_MULTIPLIER"});
    return specifications;
}

} // namespace Kratos
