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
#include <unordered_map>
#include <unordered_set>
#include <vector>

// External includes

// Project includes
#include "geometries/geometry.h"
#include "includes/condition.h"
#include "includes/node.h"
#include "utilities/math_utils.h"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class NodalNormalDerivativesUtilities
 * @ingroup ContactStructuralMechanicsApplication
 * @brief The derivatives of the nodal normals of a facet of the slave surface
 * @details The nodal normal is the normalized sum of the unit normals of the facets of the node (Mataix, eqs. 4.102 and 4.103), so it depends on the
 * displacements of all of them. The facets of each node are the ones of NEIGHBOUR_CONDITIONS. Without them only the facet itself is considered
 * @tparam TDim The dimension of the problem
 * @tparam TNumNodes The number of nodes of the facet
 * @author Vicente Mataix Ferrandiz
 */
template<std::size_t TDim, std::size_t TNumNodes>
class NodalNormalDerivativesUtilities
{
public:
    ///@name Type Definitions
    ///@{

    /// The index type
    using IndexType = std::size_t;

    /// The geometry type
    using GeometryType = Geometry<Node>;

    /// The derivatives of the nodal normals: first respect to the DoF of the facet, then to the ones of the exterior nodes
    using DeltaNormalsType = std::vector<BoundedMatrix<double, TNumNodes, TDim>>;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Computes the derivatives of the nodal normals
     * @param rGeometry The facet
     * @param rDeltaNormals The derivatives, in the order of the displacements of the facet and then the ones of GetExteriorNodes
     */
    static void CalculateDeltaNormals(
        const GeometryType& rGeometry,
        DeltaNormalsType& rDeltaNormals
        )
    {
        // The column of each node
        std::unordered_map<IndexType, IndexType> columns;
        for (const Node& r_node : rGeometry) columns.insert({r_node.Id(), columns.size()});

        // The normal of a facet in one of its nodes, and its derivatives, added to the ones of a node of the condition
        Matrix local_coordinates, jacobian, gradients;
        const auto add_facet = [&](const GeometryType& rFacet, const IndexType LocalNode, const IndexType Node, array_1d<double, 3>& rSumNormals) {
            array_1d<double, 3> point = ZeroVector(3);
            rFacet.PointsLocalCoordinates(local_coordinates);
            for (IndexType i = 0; i < TDim - 1; ++i) point[i] = local_coordinates(LocalNode, i);
            rFacet.Jacobian(jacobian, point);
            rFacet.ShapeFunctionsLocalGradients(gradients, point);

            array_1d<double, 3> tangent_xi = ZeroVector(3), tangent_eta = ZeroVector(3), delta_xi, delta_eta, normal, delta_normal, aux;
            for (IndexType i = 0; i < TDim; ++i) tangent_xi[i] = jacobian(i, 0);
            if constexpr (TDim == 2) {
                tangent_eta[2] = 1.0;
            } else {
                for (IndexType i = 0; i < TDim; ++i) tangent_eta[i] = jacobian(i, 1);
            }
            MathUtils<double>::CrossProduct(normal, tangent_xi, tangent_eta);
            const double norm_normal = norm_2(normal);
            normal /= norm_normal;
            noalias(rSumNormals) += normal;

            for (IndexType j = 0; j < rFacet.PointsNumber(); ++j) {
                const auto it_column = columns.insert({rFacet[j].Id(), columns.size()}).first;
                if (rDeltaNormals.size() < TDim * columns.size()) rDeltaNormals.resize(TDim * columns.size(), ZeroMatrix(TNumNodes, TDim));
                for (IndexType direction = 0; direction < TDim; ++direction) {
                    noalias(delta_xi) = ZeroVector(3);
                    noalias(delta_eta) = ZeroVector(3);
                    delta_xi[direction] = gradients(j, 0);
                    if constexpr (TDim == 3) delta_eta[direction] = gradients(j, 1);
                    MathUtils<double>::CrossProduct(delta_normal, delta_xi, tangent_eta);
                    MathUtils<double>::CrossProduct(aux, tangent_xi, delta_eta);
                    noalias(delta_normal) += aux;
                    const double projection = inner_prod(delta_normal, normal);
                    for (IndexType i = 0; i < TDim; ++i) {
                        rDeltaNormals[TDim * it_column->second + direction](Node, i) += (delta_normal[i] - projection * normal[i]) / norm_normal;
                    }
                }
            }
        };

        // The nodal normals are the normalized sum of the unit normals of the facets
        rDeltaNormals.clear();
        for (IndexType i_node = 0; i_node < TNumNodes; ++i_node) {
            const Node& r_node = rGeometry[i_node];
            array_1d<double, 3> sum_normals = ZeroVector(3);
            if (r_node.Has(NEIGHBOUR_CONDITIONS) && r_node.GetValue(NEIGHBOUR_CONDITIONS).size() > 0) {
                for (const auto& p_neighbour : r_node.GetValue(NEIGHBOUR_CONDITIONS).GetContainer()) {
                    const GeometryType& r_facet = p_neighbour->GetGeometry();
                    for (IndexType j = 0; j < r_facet.PointsNumber(); ++j) {
                        if (r_facet[j].Id() == r_node.Id()) add_facet(r_facet, j, i_node, sum_normals);
                    }
                }
            } else {
                add_facet(rGeometry, i_node, i_node, sum_normals);
            }

            const double norm_sum = norm_2(sum_normals);
            const array_1d<double, 3> normal = sum_normals / norm_sum;
            for (auto& r_delta_normal : rDeltaNormals) {
                double projection = 0.0;
                for (IndexType i = 0; i < TDim; ++i) projection += r_delta_normal(i_node, i) * normal[i];
                for (IndexType i = 0; i < TDim; ++i) r_delta_normal(i_node, i) = (r_delta_normal(i_node, i) - projection * normal[i]) / norm_sum;
            }
        }
    }

    /**
     * @brief The nodes of the neighbour facets which are not in the facet, and modify the normals of its nodes
     * @param rGeometry The facet
     */
    static std::vector<const Node*> GetExteriorNodes(const GeometryType& rGeometry)
    {
        std::vector<const Node*> exterior_nodes;

        // NOTE: The order must be the same as in CalculateDeltaNormals
        std::unordered_set<IndexType> ids;
        for (const Node& r_node : rGeometry) ids.insert(r_node.Id());
        for (const Node& r_node : rGeometry) {
            if (!r_node.Has(NEIGHBOUR_CONDITIONS)) continue;
            for (const auto& p_neighbour : r_node.GetValue(NEIGHBOUR_CONDITIONS).GetContainer()) {
                for (const Node& r_other_node : p_neighbour->GetGeometry()) {
                    if (ids.insert(r_other_node.Id()).second) exterior_nodes.push_back(&r_other_node);
                }
            }
        }
        return exterior_nodes;
    }

    ///@}
}; // class NodalNormalDerivativesUtilities

///@}

} // namespace Kratos
