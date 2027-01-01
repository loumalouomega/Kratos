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
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>

// Project includes
#include "constraints/linear_master_slave_constraint.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_elements/interface_elements/embedded_beam_interface_element.h"
#include "custom_utilities/embedded_entity_utility.h"

namespace Kratos
{

namespace
{

using HostGeometry = Geometry<Node>;

struct HostBox
{
    array_1d<double, 3> Lower, Upper;
    double Size;
};

/// Nearest point of the line, surface or volume of the geometry, without its limits. Returns false without convergence
bool ProjectOnHost(
    const HostGeometry& rGeometry,
    const array_1d<double, 3>& rPoint,
    const double Size,
    array_1d<double, 3>& rLocalCoordinates,
    Vector& rShapeFunctions,
    array_1d<double, 3>& rDistance)
{
    const std::size_t dimension = rGeometry.LocalSpaceDimension();
    Matrix gradients, matrix(dimension, dimension), inverse(dimension, dimension);
    noalias(rLocalCoordinates) = ZeroVector(3);
    for (std::size_t iteration = 0; iteration < 30; ++iteration) {
        rGeometry.ShapeFunctionsValues(rShapeFunctions, rLocalCoordinates);
        rGeometry.ShapeFunctionsLocalGradients(gradients, rLocalCoordinates);
        noalias(rDistance) = rPoint;
        std::array<array_1d<double, 3>, 3> tangents;
        tangents.fill(ZeroVector(3));
        for (std::size_t i = 0; i < rGeometry.size(); ++i) {
            const auto& r_position = rGeometry[i].GetInitialPosition().Coordinates();
            noalias(rDistance) -= rShapeFunctions[i] * r_position;
            for (std::size_t d = 0; d < dimension; ++d) noalias(tangents[d]) += gradients(i, d) * r_position;
        }
        Vector residual(dimension);
        for (std::size_t d = 0; d < dimension; ++d) {
            residual[d] = inner_prod(tangents[d], rDistance);
            for (std::size_t e = 0; e < dimension; ++e) matrix(d, e) = inner_prod(tangents[d], tangents[e]);
        }
        double determinant;
        MathUtils<double>::InvertMatrix(matrix, inverse, determinant, -1.0);
        const Vector increment = prod(inverse, residual);
        for (std::size_t d = 0; d < dimension; ++d) rLocalCoordinates[d] += increment[d];
        const double norm = norm_2(increment);
        if (!(norm < 1.0e3)) return false;
        if (norm < 1.0e-12) break;
        if (iteration == 29 && norm > 1.0e-6) return false;
    }
    rGeometry.ShapeFunctionsValues(rShapeFunctions, rLocalCoordinates);
    noalias(rDistance) = rPoint;
    for (std::size_t i = 0; i < rGeometry.size(); ++i) noalias(rDistance) -= rShapeFunctions[i] * rGeometry[i].GetInitialPosition().Coordinates();
    return true;
}

/// How much the point is outside of the element, in local coordinates
double CalculateLocalDistance(const HostGeometry& rGeometry, const array_1d<double, 3>& rLocalCoordinates)
{
    const double x = rLocalCoordinates[0], y = rLocalCoordinates[1], z = rLocalCoordinates[2];
    switch (rGeometry.GetGeometryFamily()) {
        case GeometryData::KratosGeometryFamily::Kratos_Triangle: return std::max({-x, -y, x + y - 1.0});
        case GeometryData::KratosGeometryFamily::Kratos_Tetrahedra: return std::max({-x, -y, -z, x + y + z - 1.0});
        case GeometryData::KratosGeometryFamily::Kratos_Prism: return std::max({-x, -y, x + y - 1.0, -z, z - 1.0});
        case GeometryData::KratosGeometryFamily::Kratos_Quadrilateral: return std::max(std::abs(x), std::abs(y)) - 1.0;
        case GeometryData::KratosGeometryFamily::Kratos_Hexahedra: return std::max({std::abs(x), std::abs(y), std::abs(z)}) - 1.0;
        default: KRATOS_ERROR << "The host elements can only be triangles, quadrilaterals, tetrahedra, prisms or hexahedra: " << rGeometry << std::endl;
    }
}

} // namespace

std::vector<EmbeddedEntityUtility::Host> EmbeddedEntityUtility::FindHosts(
    const std::vector<array_1d<double, 3>>& rPoints,
    ModelPart& rHostModelPart,
    const double Tolerance,
    const double MaximumEccentricity,
    const bool AllowMissing)
{
    KRATOS_TRY

    auto& r_elements = rHostModelPart.Elements();
    const auto it_begin = r_elements.ptr_begin();
    std::vector<HostBox> boxes(r_elements.size());
    IndexPartition<std::size_t>(boxes.size()).for_each([&](const std::size_t Index) {
        const auto& r_geometry = (*(it_begin + Index))->GetGeometry();
        auto& r_box = boxes[Index];
        r_box.Lower = r_geometry[0].GetInitialPosition().Coordinates();
        r_box.Upper = r_box.Lower;
        for (const auto& r_node : r_geometry) {
            for (std::size_t k = 0; k < 3; ++k) {
                r_box.Lower[k] = std::min(r_box.Lower[k], r_node.GetInitialPosition()[k]);
                r_box.Upper[k] = std::max(r_box.Upper[k], r_node.GetInitialPosition()[k]);
            }
        }
        r_box.Size = norm_2(r_box.Upper - r_box.Lower);
        const bool is_shell = r_geometry.LocalSpaceDimension() < r_geometry.WorkingSpaceDimension();
        // The sides of the quadratic elements can be out of the box of the nodes
        double margin = std::max(Tolerance, r_geometry.size() > 4 ? 0.1 : 0.0) * r_box.Size;
        if (is_shell) margin += MaximumEccentricity > 0.0 ? MaximumEccentricity : r_box.Size;
        for (std::size_t k = 0; k < 3; ++k) {
            r_box.Lower[k] -= margin;
            r_box.Upper[k] += margin;
        }
    });

    std::vector<Host> hosts(rPoints.size());
    IndexPartition<std::size_t>(rPoints.size()).for_each([&](const std::size_t Index) {
        const auto& r_point = rPoints[Index];
        auto& r_host = hosts[Index];
        double best = std::numeric_limits<double>::max();
        array_1d<double, 3> local_coordinates, distance;
        Vector shape_functions;
        for (std::size_t i = 0; i < boxes.size(); ++i) {
            const auto& r_box = boxes[i];
            bool is_inside = true;
            for (std::size_t k = 0; k < 3 && is_inside; ++k) is_inside = r_point[k] >= r_box.Lower[k] && r_point[k] <= r_box.Upper[k];
            if (!is_inside) continue;
            const auto& r_geometry = (*(it_begin + i))->GetGeometry();
            if (!ProjectOnHost(r_geometry, r_point, r_box.Size, local_coordinates, shape_functions, distance)) continue;
            const double outside = CalculateLocalDistance(r_geometry, local_coordinates);
            if (outside > Tolerance) continue;
            const double eccentricity = norm_2(distance);
            const bool is_shell = r_geometry.LocalSpaceDimension() < r_geometry.WorkingSpaceDimension();
            if (is_shell ? eccentricity > (MaximumEccentricity > 0.0 ? MaximumEccentricity : r_box.Size) : eccentricity > Tolerance * r_box.Size) continue;
            // The nearest one, and the first one for the points that several elements share
            const double value = (is_shell ? eccentricity : 0.0) + std::max(outside, 0.0) * r_box.Size;
            if (value < best - 1.0e-9 * r_box.Size) {
                best = value;
                r_host.pElement = *(it_begin + i);
                r_host.ShapeFunctions = shape_functions;
                noalias(r_host.Eccentricity) = is_shell ? distance : ZeroVector(3);
            }
        }
    });
    for (std::size_t i = 0; i < hosts.size() && !AllowMissing; ++i) {
        KRATOS_ERROR_IF_NOT(hosts[i].pElement) << "No element of " << rHostModelPart.FullName() << " has the point " << rPoints[i] << "." << std::endl;
    }
    return hosts;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double EmbeddedEntityUtility::TieNodes(
    ModelPart& rEmbeddedModelPart,
    ModelPart& rHostModelPart,
    const double Tolerance,
    const double MaximumEccentricity,
    const bool KeepRelativeDisplacement)
{
    KRATOS_TRY

    std::vector<array_1d<double, 3>> points;
    for (const auto& r_node : rEmbeddedModelPart.Nodes()) points.push_back(r_node.GetInitialPosition().Coordinates());
    const auto hosts = FindHosts(points, rHostModelPart, Tolerance, MaximumEccentricity);

    // A node of the host that follows others in other constraints cannot be a master: the constraints are not chained
    std::size_t id = 0;
    std::set<std::pair<std::size_t, std::size_t>> slave_dofs;
    for (const auto& r_constraint : rEmbeddedModelPart.GetRootModelPart().MasterSlaveConstraints()) {
        id = std::max(id, r_constraint.Id());
        for (const auto& rp_dof : r_constraint.GetSlaveDofsVector()) slave_dofs.insert({rp_dof->Id(), rp_dof->GetVariable().Key()});
    }
    const std::array<const Variable<double>*, 3> displacements = {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z}, rotations = {&ROTATION_X, &ROTATION_Y, &ROTATION_Z};

    double maximum_eccentricity = 0.0;
    std::size_t index = 0;
    for (auto& r_node : rEmbeddedModelPart.Nodes()) {
        const auto& r_host = hosts[index++];
        auto& r_geometry = r_host.pElement->GetGeometry();
        const auto& r_e = r_host.Eccentricity;
        const double eccentricity = norm_2(r_e);
        maximum_eccentricity = std::max(maximum_eccentricity, eccentricity);
        for (auto& r_host_node : r_geometry) {
            KRATOS_ERROR_IF(r_host_node.Id() == r_node.Id()) << "The node " << r_node.Id() << " belongs to the host element " << r_host.pElement->Id() << "." << std::endl;
        }
        const std::size_t dimension = r_geometry.WorkingSpaceDimension();
        const bool has_rotations = eccentricity > 0.0 && r_geometry[0].HasDofFor(ROTATION_X);
        KRATOS_ERROR_IF(eccentricity > 1.0e-6 * r_geometry.Length() && !has_rotations) << "The node " << r_node.Id() << " is at the distance " << eccentricity << " of the element " << r_host.pElement->Id() << ", which does not have rotations." << std::endl;
        // (r x e)_k
        const BoundedMatrix<double, 3, 3> cross_product = [&]() {
            BoundedMatrix<double, 3, 3> result = ZeroMatrix(3, 3);
            result(0, 1) = r_e[2]; result(0, 2) = -r_e[1];
            result(1, 2) = r_e[0]; result(1, 0) = -r_e[2];
            result(2, 0) = r_e[1]; result(2, 1) = -r_e[0];
            return result;
        }();
        for (std::size_t k = 0; k < dimension; ++k) {
            MasterSlaveConstraint::DofPointerVectorType masters, slaves = {r_node.pGetDof(*displacements[k])};
            std::vector<double> weights;
            for (std::size_t i = 0; i < r_geometry.size(); ++i) {
                const double value = r_host.ShapeFunctions[i];
                if (std::abs(value) < 1.0e-12) continue;
                masters.push_back(r_geometry[i].pGetDof(*displacements[k]));
                weights.push_back(value);
                for (std::size_t r = 0; r < 3 && has_rotations; ++r) {
                    if (cross_product(k, r) == 0.0) continue;
                    masters.push_back(r_geometry[i].pGetDof(*rotations[r]));
                    weights.push_back(value * cross_product(k, r));
                }
            }
            Matrix relation(1, weights.size());
            for (std::size_t i = 0; i < weights.size(); ++i) relation(0, i) = weights[i];
            if (!slave_dofs.empty()) {
                for (const auto& rp_dof : masters) {
                    KRATOS_ERROR_IF(slave_dofs.count({rp_dof->Id(), rp_dof->GetVariable().Key()})) << "The node " << rp_dof->Id() << " of the host of the node " << r_node.Id() << " depends on other nodes by a constraint." << std::endl;
                }
            }
            Vector constant = ZeroVector(1);
            if (KeepRelativeDisplacement) {
                constant[0] = slaves[0]->GetSolutionStepValue();
                for (std::size_t i = 0; i < weights.size(); ++i) constant[0] -= weights[i] * masters[i]->GetSolutionStepValue();
            }
            rEmbeddedModelPart.AddMasterSlaveConstraint(Kratos::make_shared<LinearMasterSlaveConstraint>(++id, masters, slaves, relation, constant));
        }
    }
    return maximum_eccentricity;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void EmbeddedEntityUtility::ActivateTrusses(
    ModelPart& rModelPart,
    const Vector& rStresses)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(rStresses.size() != rModelPart.NumberOfElements()) << "There are " << rStresses.size() << " stresses and " << rModelPart.NumberOfElements() << " elements." << std::endl;
    const auto& r_process_info = rModelPart.GetProcessInfo();
    std::size_t index = 0;
    for (auto& r_element : rModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.size() != 2) << "The elements must have two nodes." << std::endl;
        const array_1d<double, 3> axis = r_geometry[1].GetInitialPosition().Coordinates() - r_geometry[0].GetInitialPosition().Coordinates();
        const array_1d<double, 3> displacement = r_geometry[1].FastGetSolutionStepValue(DISPLACEMENT) - r_geometry[0].FastGetSolutionStepValue(DISPLACEMENT);
        const Vector strain = ScalarVector(1, inner_prod(axis, displacement) / inner_prod(axis, axis)), stress = ScalarVector(1, rStresses[index++]);
        r_element.Set(ACTIVE, true);
        r_element.Initialize(r_process_info);
        std::vector<ConstitutiveLaw::Pointer> laws;
        r_element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, laws, r_process_info);
        KRATOS_ERROR_IF(laws.empty()) << "The element " << r_element.Id() << " does not give its laws." << std::endl;
        for (auto& rp_law : laws) rp_law->SetInitialState(Kratos::make_intrusive<InitialState>(strain, stress));
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void EmbeddedEntityUtility::LinkBeamInterfaces(
    ModelPart& rInterfaceModelPart,
    ModelPart& rHostModelPart,
    const double Radius,
    const std::size_t NumberOfPoints,
    const double Tolerance)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(Radius < 0.0) << "The radius is negative." << std::endl;
    KRATOS_ERROR_IF(Radius > 0.0 && NumberOfPoints < 3) << "The perimeter needs at least three points." << std::endl;
    const bool is_2d = rHostModelPart.NumberOfElements() > 0 && rHostModelPart.ElementsBegin()->GetGeometry().WorkingSpaceDimension() == 2;
    const std::size_t number_of_points = Radius == 0.0 ? 1 : is_2d ? 2 : NumberOfPoints;

    std::vector<array_1d<double, 3>> points;
    std::vector<EmbeddedBeamInterface*> interfaces;
    for (auto& r_element : rInterfaceModelPart.Elements()) {
        auto* p_interface = dynamic_cast<EmbeddedBeamInterface*>(&r_element);
        KRATOS_ERROR_IF_NOT(p_interface) << "The element " << r_element.Id() << " of " << rInterfaceModelPart.FullName() << " is not EmbeddedBeamInterfaceElement." << std::endl;
        interfaces.push_back(p_interface);
        const auto centre = p_interface->GetInterfaceCentre();
        const auto axes = p_interface->GetInterfaceAxes();
        for (std::size_t i = 0; i < number_of_points; ++i) {
            const double angle = 2.0 * Globals::Pi * i / number_of_points;
            points.push_back(centre + Radius * (std::cos(angle) * row(axes, 1) + std::sin(angle) * row(axes, 2)));
        }
    }

    const auto hosts = FindHosts(points, rHostModelPart, Tolerance, 0.0, true);
    for (std::size_t i = 0; i < interfaces.size(); ++i) {
        std::map<std::size_t, std::pair<Node::Pointer, double>> nodes;
        std::size_t number_of_hosts = 0;
        for (std::size_t j = 0; j < number_of_points; ++j) {
            const auto& r_host = hosts[i * number_of_points + j];
            if (!r_host.pElement) continue;
            auto& r_geometry = r_host.pElement->GetGeometry();
            KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() != r_geometry.WorkingSpaceDimension()) << "The beams can only be embedded in solids, and the element " << r_host.pElement->Id() << " is not one." << std::endl;
            ++number_of_hosts;
            for (std::size_t n = 0; n < r_geometry.size(); ++n) {
                if (std::abs(r_host.ShapeFunctions[n]) < 1.0e-12) continue;
                nodes.try_emplace(r_geometry[n].Id(), r_geometry(n), 0.0).first->second.second += r_host.ShapeFunctions[n];
            }
        }
        KRATOS_ERROR_IF(number_of_hosts == 0) << "No element of " << rHostModelPart.FullName() << " has the point " << interfaces[i]->GetInterfaceCentre() << " or its perimeter." << std::endl;
        std::vector<Node::Pointer> host_nodes;
        Vector factors(nodes.size());
        for (const auto& r_pair : nodes) {
            factors[host_nodes.size()] = r_pair.second.second / number_of_hosts;
            host_nodes.push_back(r_pair.second.first);
        }
        interfaces[i]->SetHostNodes(host_nodes, factors);
    }

    KRATOS_CATCH("")
}

void EmbeddedEntityUtility::ResetBeamInterfaces(ModelPart& rInterfaceModelPart)
{
    for (auto& r_element : rInterfaceModelPart.Elements()) {
        auto* p_interface = dynamic_cast<EmbeddedBeamInterface*>(&r_element);
        KRATOS_ERROR_IF_NOT(p_interface) << "The element " << r_element.Id() << " of " << rInterfaceModelPart.FullName() << " is not EmbeddedBeamInterfaceElement." << std::endl;
        p_interface->ResetReference();
    }
}

} // namespace Kratos
