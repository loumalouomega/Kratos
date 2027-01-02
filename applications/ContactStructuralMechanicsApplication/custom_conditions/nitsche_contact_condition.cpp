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
#include <limits>

// External includes

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/nitsche_contact_condition.h"
#include "custom_elements/solid_elements/axisym_small_displacement.h"
#include "custom_elements/solid_elements/axisym_total_lagrangian.h"
#include "custom_elements/solid_elements/total_lagrangian.h"
#include "custom_elements/solid_elements/updated_lagrangian.h"
#include "custom_utilities/contact_offset_utilities.h"

namespace Kratos
{

namespace NitscheContactInternals
{

using IndexType = std::size_t;
using GeometryType = Geometry<Node>;
using Array3 = array_1d<double, 3>;

/// Directions of each component of the stress
std::vector<std::array<IndexType, 2>> GetComponents(const IndexType StrainSize)
{
    if (StrainSize == 3) return {{0, 0}, {1, 1}, {0, 1}};
    if (StrainSize == 4) return {{0, 0}, {1, 1}, {2, 2}, {0, 1}};
    if (StrainSize == 6) return {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};
    KRATOS_ERROR << "The contact of Nitsche is not available for laws with " << StrainSize << " strains." << std::endl;
}

/// Values of the integration points for the one in other position, with the polynomial of least squares
Vector CalculateExtrapolation(const GeometryType::IntegrationPointsArrayType& rPoints, const Array3& rLocal, const IndexType Dimension, const bool IsSimplex)
{
    const IndexType number_of_points = rPoints.size();
    const auto get_basis = [&](const Array3& rPosition, const IndexType Order) {
        std::vector<double> basis{1.0};
        if (Order > 0) for (IndexType i = 0; i < Dimension; ++i) basis.push_back(rPosition[i]);
        if (Order > 1) {
            for (IndexType i = 0; i < Dimension; ++i) for (IndexType j = i + 1; j < Dimension; ++j) basis.push_back(rPosition[i] * rPosition[j]);
            if (Dimension == 3) basis.push_back(rPosition[0] * rPosition[1] * rPosition[2]);
        }
        return basis;
    };
    IndexType order = number_of_points > Dimension ? 1 : 0;
    if (!IsSimplex) order = number_of_points >= (Dimension == 3 ? 8u : 4u) ? 2 : 0;

    const auto position = get_basis(rLocal, order);
    const IndexType size = position.size();
    Matrix values(number_of_points, size), normal_matrix, inverse;
    for (IndexType i = 0; i < number_of_points; ++i) {
        const auto basis = get_basis(rPoints[i].Coordinates(), order);
        for (IndexType j = 0; j < size; ++j) values(i, j) = basis[j];
    }
    normal_matrix = prod(trans(values), values);
    double determinant;
    MathUtils<double>::InvertMatrix(normal_matrix, inverse, determinant, -1.0);
    Vector basis(size);
    for (IndexType i = 0; i < size; ++i) basis[i] = position[i];
    return prod(values, Vector(prod(inverse, basis)));
}

/// Covariant vectors of a face, with the derivatives of the functions and the positions of the nodes (one by row)
std::array<Array3, 2> CalculateTangents(const Matrix& rGradients, const Matrix& rPositions)
{
    std::array<Array3, 2> result;
    result[0] = ZeroVector(3);
    result[1] = ZeroVector(3);
    for (IndexType a = 0; a < rGradients.size2(); ++a) for (IndexType i = 0; i < rGradients.size1(); ++i) for (IndexType k = 0; k < 3; ++k) result[a][k] += rGradients(i, a) * rPositions(i, k);
    if (rGradients.size2() == 1) result[1][2] = 1.0; // Out of the plane, so the product is the normal
    return result;
}

Matrix GetPositions(const GeometryType& rGeometry, const bool IsCurrent)
{
    Matrix result(rGeometry.size(), 3);
    for (IndexType i = 0; i < rGeometry.size(); ++i) {
        const auto& r_initial = rGeometry[i].GetInitialPosition();
        for (IndexType k = 0; k < 3; ++k) result(i, k) = r_initial[k];
        if (IsCurrent) for (IndexType k = 0; k < 3; ++k) result(i, k) += rGeometry[i].FastGetSolutionStepValue(DISPLACEMENT)[k];
    }
    return result;
}

Array3 Interpolate(const Vector& rFunctions, const Matrix& rValues)
{
    Array3 result = ZeroVector(3);
    for (IndexType i = 0; i < rFunctions.size(); ++i) for (IndexType k = 0; k < 3; ++k) result[k] += rFunctions[i] * rValues(i, k);
    return result;
}

/// Nearest point of a face to another one
struct Projection
{
    Array3 Local;
    Vector Functions;
    Matrix Gradients;
    std::array<Array3, 2> Tangents;
    std::array<std::array<Array3, 2>, 2> Curvatures;       /// Second derivatives of the position
    std::array<std::array<Vector, 2>, 2> SecondDerivatives; /// Of the functions
    Array3 Distance;                                       /// From the face to the point
    BoundedMatrix<double, 2, 2> InverseSystem;             /// Of the equations of the projection
    BoundedMatrix<double, 2, 2> InverseMetric;
    bool IsConverged = false;
};

Projection CalculateProjection(const GeometryType& rFace, const Matrix& rPositions, const Array3& rPoint, const Array3& rInitialLocal)
{
    Projection result;
    const IndexType dimension = rFace.LocalSpaceDimension();
    result.Local = rInitialLocal;
    const double tolerance = 1.0e-12;
    for (IndexType iteration = 0; iteration < 30; ++iteration) {
        rFace.ShapeFunctionsValues(result.Functions, result.Local);
        rFace.ShapeFunctionsLocalGradients(result.Gradients, result.Local);
        result.Tangents = CalculateTangents(result.Gradients, rPositions);
        noalias(result.Distance) = rPoint - Interpolate(result.Functions, rPositions);
        // The gradients have order two at most in each coordinate, so the central difference is exact
        for (IndexType b = 0; b < 2; ++b) for (IndexType a = 0; a < 2; ++a) {
            result.SecondDerivatives[a][b] = ZeroVector(rFace.size());
            result.Curvatures[a][b] = ZeroVector(3);
        }
        for (IndexType b = 0; b < dimension; ++b) {
            Array3 forward = result.Local, backward = result.Local;
            forward[b] += 0.5;
            backward[b] -= 0.5;
            Matrix forward_gradients, backward_gradients;
            rFace.ShapeFunctionsLocalGradients(forward_gradients, forward);
            rFace.ShapeFunctionsLocalGradients(backward_gradients, backward);
            for (IndexType a = 0; a < dimension; ++a) {
                for (IndexType i = 0; i < rFace.size(); ++i) result.SecondDerivatives[a][b][i] = forward_gradients(i, a) - backward_gradients(i, a);
                result.Curvatures[a][b] = Interpolate(result.SecondDerivatives[a][b], rPositions);
            }
        }

        BoundedMatrix<double, 2, 2> metric, system;
        for (IndexType a = 0; a < 2; ++a) for (IndexType b = 0; b < 2; ++b) {
            metric(a, b) = inner_prod(result.Tangents[a], result.Tangents[b]);
            system(a, b) = metric(a, b) - inner_prod(result.Distance, result.Curvatures[a][b]);
        }
        double determinant;
        MathUtils<double>::InvertMatrix2(metric, result.InverseMetric, determinant);
        // Far from a curved face the equations can be singular
        const double metric_determinant = determinant;
        determinant = system(0, 0) * system(1, 1) - system(0, 1) * system(1, 0);
        if (determinant < 1.0e-3 * metric_determinant) system = metric;
        MathUtils<double>::InvertMatrix2(system, result.InverseSystem, determinant);

        double change = 0.0;
        for (IndexType a = 0; a < dimension; ++a) {
            double increment = 0.0;
            for (IndexType b = 0; b < dimension; ++b) increment += result.InverseSystem(a, b) * inner_prod(result.Distance, result.Tangents[b]);
            change = std::max(change, std::abs(increment));
            result.Local[a] += increment;
        }
        if (change < tolerance) {
            result.IsConverged = true;
            break;
        }
        if (norm_inf(result.Local) > 10.0) break;
    }
    return result;
}

} // namespace NitscheContactInternals

/***********************************************************************************/
/***********************************************************************************/

NitscheContactCondition::NitscheContactCondition(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties, Element::Pointer pParent, GeometryType::Pointer pMaster, const std::vector<IntegrationPointData>& rPoints)
    : Condition(NewId, pGeometry, pProperties),
      mpParent(pParent),
      mpMaster(pMaster),
      mPoints(rPoints)
{
}

Condition::Pointer NitscheContactCondition::Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<NitscheContactCondition>(NewId, GetGeometry().Create(rThisNodes), pProperties);
}

Condition::Pointer NitscheContactCondition::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<NitscheContactCondition>(NewId, pGeometry, pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

NitscheContactCondition::IndexType NitscheContactCondition::GetSystemSize() const
{
    return (mpParent->GetGeometry().size() + mpMaster->size()) * mpParent->GetGeometry().LocalSpaceDimension();
}

const Node& NitscheContactCondition::GetNode(const IndexType Index) const
{
    const auto& r_parent = mpParent->GetGeometry();
    return Index < r_parent.size() ? r_parent[Index] : (*mpMaster)[Index - r_parent.size()];
}

void NitscheContactCondition::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (IndexType i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

void NitscheContactCondition::GetDofList(DofsVectorType& rConditionalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    const IndexType dimension = mpParent->GetGeometry().LocalSpaceDimension();
    const IndexType number_of_nodes = GetSystemSize() / dimension;
    rConditionalDofList.resize(0);
    rConditionalDofList.reserve(GetSystemSize());
    for (IndexType i = 0; i < number_of_nodes; ++i) {
        const auto& r_node = GetNode(i);
        rConditionalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rConditionalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        if (dimension == 3) rConditionalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
    }
}

/***********************************************************************************/
/***********************************************************************************/

void NitscheContactCondition::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, nullptr, rCurrentProcessInfo);
}

void NitscheContactCondition::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, nullptr, rCurrentProcessInfo);
}

void NitscheContactCondition::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, nullptr, rCurrentProcessInfo);
}

std::vector<NitscheContactCondition::PointResults> NitscheContactCondition::CalculateResults(const ProcessInfo& rCurrentProcessInfo) const
{
    std::vector<PointResults> results;
    CalculateAll(nullptr, nullptr, &results, rCurrentProcessInfo);
    return results;
}

/***********************************************************************************/
/***********************************************************************************/

void NitscheContactCondition::InitializeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo)
{
    if (!(GetProperties().Has(FRICTION_COEFFICIENT) && GetProperties()[FRICTION_COEFFICIENT] > 0.0) && !(GetProperties().Has(TRESCA_FRICTION_THRESHOLD) && GetProperties()[TRESCA_FRICTION_THRESHOLD] > 0.0)) return;
    for (auto& r_point : mPoints) r_point.IsReversed = false;
    for (const auto& r_result : CalculateResults(rCurrentProcessInfo)) {
        auto& r_point = mPoints[r_result.Index];
        r_point.IsReversed = inner_prod(r_result.SlipDirection, r_point.SlipDirection) < 0.0;
        if (r_point.IsReversed) r_point.SlipDirection = ZeroVector(3);
        else noalias(r_point.SlipDirection) = r_result.SlipDirection;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void NitscheContactCondition::CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, std::vector<PointResults>* pResults, const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    using namespace NitscheContactInternals;

    const auto& r_face = GetGeometry();
    const auto& r_parent = mpParent->GetGeometry();
    const auto& r_master = *mpMaster;
    const IndexType dimension = r_parent.LocalSpaceDimension(), parent_size = r_parent.size(), master_size = r_master.size();
    const IndexType parent_dofs = parent_size * dimension, system_size = GetSystemSize();

    if (pLeftHandSideMatrix != nullptr) {
        pLeftHandSideMatrix->resize(system_size, system_size, false);
        noalias(*pLeftHandSideMatrix) = ZeroMatrix(system_size, system_size);
    }
    if (pRightHandSideVector != nullptr) {
        pRightHandSideVector->resize(system_size, false);
        noalias(*pRightHandSideVector) = ZeroVector(system_size);
    }
    if (pResults != nullptr) pResults->clear();

    // The stress and the tangent of the element
    const bool is_finite_strain = dynamic_cast<const TotalLagrangian*>(mpParent.get()) != nullptr;
    const auto integration_method = mpParent->GetIntegrationMethod();
    const auto& r_integration_points = r_parent.IntegrationPoints(integration_method);
    std::vector<Vector> stresses;
    std::vector<Matrix> tangents;
    mpParent->CalculateOnIntegrationPoints(is_finite_strain ? PK2_STRESS_VECTOR : CAUCHY_STRESS_VECTOR, stresses, rCurrentProcessInfo);
    mpParent->CalculateOnIntegrationPoints(CONSTITUTIVE_MATRIX, tangents, rCurrentProcessInfo);
    KRATOS_ERROR_IF(stresses.size() != r_integration_points.size() || tangents.size() != stresses.size()) << "The element " << mpParent->Id() << " does not give the stress and the tangent for the contact of Nitsche." << std::endl;
    const IndexType strain_size = stresses[0].size();
    const auto components = GetComponents(strain_size);

    // Gradients of the functions of the element in its reference configuration, and its deformation gradient
    const Matrix parent_initial = GetPositions(r_parent, false);
    Matrix parent_displacements(parent_size, 3);
    for (IndexType i = 0; i < parent_size; ++i) for (IndexType k = 0; k < 3; ++k) parent_displacements(i, k) = r_parent[i].FastGetSolutionStepValue(DISPLACEMENT)[k];
    const auto calculate_gradients = [&](const Array3& rLocal, Matrix& rGradients, BoundedMatrix<double, 3, 3>& rDeformationGradient) {
        Matrix local_gradients;
        r_parent.ShapeFunctionsLocalGradients(local_gradients, rLocal);
        Matrix jacobian = ZeroMatrix(dimension, dimension), inverse;
        for (IndexType i = 0; i < parent_size; ++i) for (IndexType a = 0; a < dimension; ++a) for (IndexType b = 0; b < dimension; ++b) jacobian(a, b) += parent_initial(i, a) * local_gradients(i, b);
        double determinant;
        MathUtils<double>::InvertMatrix(jacobian, inverse, determinant, -1.0);
        rGradients = prod(local_gradients, inverse);
        noalias(rDeformationGradient) = IdentityMatrix(3);
        if (is_finite_strain) for (IndexType i = 0; i < parent_size; ++i) for (IndexType a = 0; a < dimension; ++a) for (IndexType b = 0; b < dimension; ++b) rDeformationGradient(a, b) += parent_displacements(i, a) * rGradients(i, b);
        return determinant;
    };

    double volume = 0.0;
    std::vector<Matrix> stress_derivatives(stresses.size()); // By the displacements of the nodes of the element
    for (IndexType g = 0; g < stresses.size(); ++g) {
        Matrix gradients;
        BoundedMatrix<double, 3, 3> deformation_gradient;
        volume += r_integration_points[g].Weight() * calculate_gradients(r_integration_points[g].Coordinates(), gradients, deformation_gradient);
        Matrix strain_matrix = ZeroMatrix(strain_size, parent_dofs);
        for (IndexType k = 0; k < strain_size; ++k) {
            const IndexType i = components[k][0], j = components[k][1];
            if (i >= dimension || j >= dimension) continue;
            for (IndexType node = 0; node < parent_size; ++node) for (IndexType c = 0; c < dimension; ++c) {
                strain_matrix(k, node * dimension + c) = i == j ? deformation_gradient(c, i) * gradients(node, i) : deformation_gradient(c, i) * gradients(node, j) + deformation_gradient(c, j) * gradients(node, i);
            }
        }
        stress_derivatives[g] = prod(tangents[g], strain_matrix);
    }

    // Parameters
    const auto& r_properties = GetProperties();
    const auto& r_parent_properties = mpParent->GetProperties();
    const double thickness = dimension == 2 && r_parent_properties.Has(THICKNESS) ? r_parent_properties[THICKNESS] : 1.0;
    const double symmetry_factor = r_properties.Has(NITSCHE_SYMMETRY_FACTOR) ? r_properties[NITSCHE_SYMMETRY_FACTOR] : 0.0;
    const double friction_coefficient = r_properties.Has(FRICTION_COEFFICIENT) ? r_properties[FRICTION_COEFFICIENT] : 0.0;
    const double friction_threshold = r_properties.Has(TRESCA_FRICTION_THRESHOLD) ? r_properties[TRESCA_FRICTION_THRESHOLD] : 0.0;
    const bool has_friction = friction_coefficient > 0.0 || friction_threshold > 0.0;
    double modulus = tangents[0](0, 0);
    if (r_parent_properties.Has(YOUNG_MODULUS)) {
        const double poisson_ratio = r_parent_properties.Has(POISSON_RATIO) ? std::min(r_parent_properties[POISSON_RATIO], 0.499) : 0.0;
        modulus = r_parent_properties[YOUNG_MODULUS] * (1.0 - poisson_ratio) / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
    }
    const Matrix face_initial = GetPositions(r_face, false), master_positions = GetPositions(r_master, true);
    double area = 0.0;
    {
        const auto& r_points = r_face.IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_2);
        for (const auto& r_point : r_points) {
            Matrix gradients;
            r_face.ShapeFunctionsLocalGradients(gradients, r_point.Coordinates());
            const auto face_tangents = CalculateTangents(gradients, face_initial);
            area += r_point.Weight() * norm_2(MathUtils<double>::CrossProduct(face_tangents[0], face_tangents[1]));
        }
    }
    const double y = r_properties[STABILIZATION_FACTOR] * volume / (area * modulus);

    // Positions of the nodes of the face in the element, and offsets of both surfaces
    Matrix parent_locals;
    r_parent.PointsLocalCoordinates(parent_locals);
    Matrix face_locals = ZeroMatrix(r_face.size(), 3);
    for (IndexType i = 0; i < r_face.size(); ++i) {
        for (IndexType j = 0; j < parent_size; ++j) if (r_parent[j].Id() == r_face[i].Id()) for (IndexType k = 0; k < dimension; ++k) face_locals(i, k) = parent_locals(j, k);
    }
    const bool is_simplex = parent_size == (dimension == 2 ? 3 : 4) || parent_size == (dimension == 2 ? 6 : 10);

    for (const auto& r_point : mPoints) {
        // Slave side
        Vector face_functions, parent_functions;
        Matrix face_gradients, parent_gradients;
        r_face.ShapeFunctionsValues(face_functions, r_point.SlaveLocal);
        r_face.ShapeFunctionsLocalGradients(face_gradients, r_point.SlaveLocal);
        const Array3 parent_local = Interpolate(face_functions, face_locals);
        r_parent.ShapeFunctionsValues(parent_functions, parent_local);
        BoundedMatrix<double, 3, 3> deformation_gradient;
        calculate_gradients(parent_local, parent_gradients, deformation_gradient);
        const Array3 position = Interpolate(parent_functions, parent_initial) + Interpolate(parent_functions, parent_displacements);
        const auto face_tangents = CalculateTangents(face_gradients, face_initial);
        Array3 initial_normal = MathUtils<double>::CrossProduct(face_tangents[0], face_tangents[1]);
        const double jacobian = norm_2(initial_normal);
        initial_normal /= jacobian;
        const double weight = r_point.Weight * jacobian * thickness;

        // Master side
        const auto projection = CalculateProjection(r_master, master_positions, position, r_point.MasterLocal);
        if (!projection.IsConverged) continue;
        Array3 master_normal = MathUtils<double>::CrossProduct(projection.Tangents[0], projection.Tangents[1]);
        master_normal /= norm_2(master_normal);
        const Array3 normal = -master_normal;
        double penetration = inner_prod(projection.Distance, normal);
        for (IndexType i = 0; i < r_face.size(); ++i) penetration += face_functions[i] * ContactOffsetUtilities::GetOffset(r_face[i]);
        for (IndexType i = 0; i < master_size; ++i) penetration += projection.Functions[i] * ContactOffsetUtilities::GetOffset(r_master[i]);

        // Traction of the element, with the reference area
        const Vector extrapolation = CalculateExtrapolation(r_integration_points, parent_local, dimension, is_simplex);
        Vector stress = ZeroVector(strain_size);
        Matrix stress_derivative = ZeroMatrix(strain_size, parent_dofs);
        for (IndexType g = 0; g < stresses.size(); ++g) {
            noalias(stress) += extrapolation[g] * stresses[g];
            noalias(stress_derivative) += extrapolation[g] * stress_derivatives[g];
        }
        Array3 traction = ZeroVector(3);
        Matrix traction_derivative = ZeroMatrix(3, system_size);
        const auto add_component = [&](const IndexType K, const IndexType I, const IndexType J) {
            // First with the stress, and then with the deformation gradient
            for (IndexType c = 0; c < 3; ++c) {
                const double factor = deformation_gradient(c, I) * initial_normal[J];
                traction[c] += factor * stress[K];
                if (factor != 0.0) for (IndexType d = 0; d < parent_dofs; ++d) traction_derivative(c, d) += factor * stress_derivative(K, d);
            }
            if (is_finite_strain && I < dimension) for (IndexType node = 0; node < parent_size; ++node) for (IndexType c = 0; c < dimension; ++c) traction_derivative(c, node * dimension + c) += parent_gradients(node, I) * stress[K] * initial_normal[J];
        };
        for (IndexType k = 0; k < strain_size; ++k) {
            add_component(k, components[k][0], components[k][1]);
            if (components[k][0] != components[k][1]) add_component(k, components[k][1], components[k][0]);
        }

        // Derivatives of the relative position, of the projection and of the normal
        Matrix relative = ZeroMatrix(3, system_size), local_derivative = ZeroMatrix(2, system_size), normal_derivative = ZeroMatrix(3, system_size);
        for (IndexType i = 0; i < parent_size; ++i) for (IndexType c = 0; c < dimension; ++c) relative(c, i * dimension + c) += parent_functions[i];
        for (IndexType i = 0; i < master_size; ++i) for (IndexType c = 0; c < dimension; ++c) relative(c, parent_dofs + i * dimension + c) -= projection.Functions[i];
        const IndexType local_dimension = dimension - 1;
        for (IndexType d = 0; d < system_size; ++d) {
            const IndexType c = d % dimension;
            const bool is_master = d >= parent_dofs;
            const IndexType node = is_master ? (d - parent_dofs) / dimension : 0;
            array_1d<double, 2> right_hand_side = ZeroVector(2);
            for (IndexType a = 0; a < local_dimension; ++a) {
                right_hand_side[a] = relative(c, d) * projection.Tangents[a][c];
                if (is_master) right_hand_side[a] += projection.Distance[c] * projection.Gradients(node, a);
            }
            for (IndexType a = 0; a < local_dimension; ++a) for (IndexType b = 0; b < local_dimension; ++b) local_derivative(a, d) += projection.InverseSystem(a, b) * right_hand_side[b];
            for (IndexType a = 0; a < local_dimension; ++a) {
                // Change of the tangent vector in the direction of the normal
                double change = is_master ? master_normal[c] * projection.Gradients(node, a) : 0.0;
                for (IndexType b = 0; b < local_dimension; ++b) change += inner_prod(master_normal, projection.Curvatures[a][b]) * local_derivative(b, d);
                for (IndexType b = 0; b < local_dimension; ++b) for (IndexType k = 0; k < 3; ++k) normal_derivative(k, d) += projection.InverseMetric(a, b) * change * projection.Tangents[b][k];
            }
        }
        // The normal is the one of the master face with the other sign, and the derivative of that one has the minus

        // Traction of the contact
        Array3 slip_direction = ZeroVector(3);
        const double normal_traction = inner_prod(traction, normal);
        const double trial = normal_traction - penetration / y;
        // Surfaces that only touch are closed, or the first iteration of a step would have no contact
        const bool is_closed = trial < 1.0e-10 * modulus;
        Array3 contact_traction = ZeroVector(3), reference_traction = has_friction ? traction : Array3(normal_traction * normal);
        Matrix contact_derivative = ZeroMatrix(3, system_size), reference_derivative = traction_derivative;
        Vector trial_derivative(system_size);
        for (IndexType d = 0; d < system_size; ++d) {
            double derivative = 0.0, normal_part = 0.0;
            for (IndexType k = 0; k < 3; ++k) {
                normal_part += normal[k] * traction_derivative(k, d) + traction[k] * normal_derivative(k, d);
                derivative -= normal[k] * relative(k, d) / y;
            }
            trial_derivative[d] = derivative + normal_part;
            if (!has_friction) for (IndexType k = 0; k < 3; ++k) reference_derivative(k, d) = normal_part * normal[k] + normal_traction * normal_derivative(k, d);
        }
        if (is_closed) {
            noalias(contact_traction) = trial * normal;
            noalias(contact_derivative) = outer_prod(Vector(normal), trial_derivative) + trial * normal_derivative;
            if (has_friction) {
                // Slip of the step, and its derivative
                Array3 slip = ZeroVector(3);
                for (IndexType i = 0; i < parent_size; ++i) noalias(slip) += parent_functions[i] * (r_parent[i].FastGetSolutionStepValue(DISPLACEMENT) - r_parent[i].FastGetSolutionStepValue(DISPLACEMENT, 1));
                Matrix slip_derivative = relative;
                for (IndexType i = 0; i < master_size; ++i) {
                    const Array3 increment = r_master[i].FastGetSolutionStepValue(DISPLACEMENT) - r_master[i].FastGetSolutionStepValue(DISPLACEMENT, 1);
                    noalias(slip) -= projection.Functions[i] * increment;
                    for (IndexType a = 0; a < local_dimension; ++a) for (IndexType d = 0; d < system_size; ++d) for (IndexType k = 0; k < 3; ++k) slip_derivative(k, d) -= projection.Gradients(i, a) * increment[k] * local_derivative(a, d);
                }
                const Array3 total = traction - slip / y;
                const double total_normal = inner_prod(total, normal);
                Array3 tangential = total - total_normal * normal;
                Matrix tangential_derivative = traction_derivative - slip_derivative / y;
                for (IndexType d = 0; d < system_size; ++d) {
                    double change = 0.0;
                    for (IndexType k = 0; k < 3; ++k) change += normal[k] * tangential_derivative(k, d) + total[k] * normal_derivative(k, d);
                    for (IndexType k = 0; k < 3; ++k) tangential_derivative(k, d) -= change * normal[k] + total_normal * normal_derivative(k, d);
                }
                const double limit = std::max(friction_threshold - friction_coefficient * trial, 0.0), size = norm_2(tangential);
                if (size > limit && !r_point.IsReversed) {
                    const Array3 direction = tangential / size;
                    slip_direction = direction;
                    for (IndexType d = 0; d < system_size; ++d) {
                        double change = 0.0;
                        for (IndexType k = 0; k < 3; ++k) change += direction[k] * tangential_derivative(k, d);
                        for (IndexType k = 0; k < 3; ++k) tangential_derivative(k, d) = limit / size * (tangential_derivative(k, d) - change * direction[k]) - friction_coefficient * trial_derivative[d] * direction[k];
                    }
                    tangential = limit * direction;
                }
                noalias(contact_traction) += tangential;
                noalias(contact_derivative) += tangential_derivative;
            }
        }

        if (pResults != nullptr) pResults->push_back({normal, contact_traction, penetration, weight, face_functions, slip_direction, static_cast<IndexType>(&r_point - mPoints.data())});
        if (pRightHandSideVector != nullptr) {
            const Array3 residual = symmetry_factor * y * (contact_traction - reference_traction);
            for (IndexType d = 0; d < system_size; ++d) for (IndexType k = 0; k < 3; ++k) (*pRightHandSideVector)[d] -= weight * (residual[k] * traction_derivative(k, d) - contact_traction[k] * relative(k, d));
        }
        if (pLeftHandSideMatrix != nullptr) {
            auto& r_matrix = *pLeftHandSideMatrix;
            if (symmetry_factor != 0.0) noalias(r_matrix) += weight * symmetry_factor * y * prod(trans(traction_derivative), Matrix(contact_derivative - reference_derivative));
            if (is_closed) {
                noalias(r_matrix) -= weight * prod(trans(relative), contact_derivative);
                // The functions of the master face change with the projection
                for (IndexType i = 0; i < master_size; ++i) for (IndexType c = 0; c < dimension; ++c) for (IndexType a = 0; a < local_dimension; ++a) {
                    const double factor = weight * contact_traction[c] * projection.Gradients(i, a);
                    for (IndexType d = 0; d < system_size; ++d) r_matrix(parent_dofs + i * dimension + c, d) += factor * local_derivative(a, d);
                }
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int NitscheContactCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mpParent == nullptr || mpMaster == nullptr) << "The condition " << Id() << " does not have the element and the master face. Create it with ContactInterfaceUtility.CreateNitscheConditions" << std::endl;
    KRATOS_ERROR_IF(dynamic_cast<const UpdatedLagrangian*>(mpParent.get()) != nullptr || dynamic_cast<const AxisymSmallDisplacement*>(mpParent.get()) != nullptr || dynamic_cast<const AxisymTotalLagrangian*>(mpParent.get()) != nullptr)
        << "The contact of Nitsche is not available for updated Lagrangian or axisymmetric elements (element " << mpParent->Id() << ")." << std::endl;
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(STABILIZATION_FACTOR) && r_properties[STABILIZATION_FACTOR] > 0.0) << "STABILIZATION_FACTOR has to be positive in the contact of Nitsche." << std::endl;
    for (IndexType i = 0; i < GetSystemSize() / mpParent->GetGeometry().LocalSpaceDimension(); ++i) {
        const auto& r_node = GetNode(i);
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_node)
    }
    return Condition::Check(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void NitscheContactCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS( rSerializer, Condition );
    rSerializer.save("Parent", mpParent);
    rSerializer.save("Master", mpMaster);
    rSerializer.save("NumberOfPoints", mPoints.size());
    for (const auto& r_point : mPoints) {
        rSerializer.save("SlaveLocal", r_point.SlaveLocal);
        rSerializer.save("MasterLocal", r_point.MasterLocal);
        rSerializer.save("Weight", r_point.Weight);
    }
}

void NitscheContactCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS( rSerializer, Condition );
    rSerializer.load("Parent", mpParent);
    rSerializer.load("Master", mpMaster);
    std::size_t size;
    rSerializer.load("NumberOfPoints", size);
    mPoints.resize(size);
    for (auto& r_point : mPoints) {
        rSerializer.load("SlaveLocal", r_point.SlaveLocal);
        rSerializer.load("MasterLocal", r_point.MasterLocal);
        rSerializer.load("Weight", r_point.Weight);
    }
}

} // namespace Kratos
