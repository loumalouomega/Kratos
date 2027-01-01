// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos Team
//

// System includes
#include <algorithm>

// External includes

// Project includes
#include "adjoint_semi_analytic_follower_load_condition.h"
#include "custom_conditions/axisym_line_load_condition_2d.h"
#include "custom_conditions/axisym_point_load_condition.h"
#include "custom_conditions/line_load_condition.h"
#include "custom_conditions/surface_load_condition_3d.h"

namespace Kratos
{

template <class TPrimalCondition>
void AdjointSemiAnalyticFollowerLoadCondition<TPrimalCondition>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    const auto& r_geometry = this->GetGeometry();

    // If the mesh is not moved the load does not depend on the displacements
    const bool is_moved = std::any_of(r_geometry.begin(), r_geometry.end(), [](const Node& rNode) {
        return norm_2(rNode.Coordinates() - rNode.GetInitialPosition().Coordinates()) > 0.0;
    });
    if (!is_moved) {
        // The load conditions only calculate the matrix in CalculateLocalSystem
        MatrixType primal_lhs;
        VectorType primal_rhs;
        this->pGetPrimalCondition()->CalculateLocalSystem(primal_lhs, primal_rhs, rCurrentProcessInfo);
        rLeftHandSideMatrix = trans(primal_lhs);
        return;
    }

    // The nodes are shared with other entities, that may be calculated at the same time. Therefore copies are perturbed
    NodesArrayType nodes;
    for (const auto& r_node : r_geometry) {
        nodes.push_back(Kratos::make_intrusive<Node>(r_node));
    }
    const auto p_condition = this->pGetPrimalCondition()->Clone(this->Id(), nodes);

    const SizeType number_of_nodes = r_geometry.size();
    const SizeType dimension = r_geometry.WorkingSpaceDimension();
    const SizeType block_size = this->GetBlockSize();
    const SizeType local_size = number_of_nodes * block_size;
    const double perturbation = 1.0e-5 * (number_of_nodes > 1 ? norm_2(r_geometry[1].Coordinates() - r_geometry[0].Coordinates()) : 1.0);

    if (rLeftHandSideMatrix.size1() != local_size || rLeftHandSideMatrix.size2() != local_size) {
        rLeftHandSideMatrix.resize(local_size, local_size, false);
    }
    noalias(rLeftHandSideMatrix) = ZeroMatrix(local_size, local_size); // The load does not depend on the rotations

    VectorType rhs_plus, rhs_minus;
    for (IndexType i = 0; i < number_of_nodes; ++i) {
        for (IndexType d = 0; d < dimension; ++d) {
            double& r_coordinate = p_condition->GetGeometry()[i].Coordinates()[d];
            const double coordinate = r_coordinate;
            r_coordinate = coordinate + perturbation;
            p_condition->CalculateRightHandSide(rhs_plus, rCurrentProcessInfo);
            r_coordinate = coordinate - perturbation;
            p_condition->CalculateRightHandSide(rhs_minus, rCurrentProcessInfo);
            r_coordinate = coordinate;
            noalias(row(rLeftHandSideMatrix, i * block_size + d)) = (rhs_minus - rhs_plus) / (2.0 * perturbation);
        }
    }

    KRATOS_CATCH("")
}

template class AdjointSemiAnalyticFollowerLoadCondition<LineLoadCondition<2>>;
template class AdjointSemiAnalyticFollowerLoadCondition<LineLoadCondition<3>>;
template class AdjointSemiAnalyticFollowerLoadCondition<SurfaceLoadCondition3D>;
template class AdjointSemiAnalyticFollowerLoadCondition<AxisymLineLoadCondition2D>;
template class AdjointSemiAnalyticFollowerLoadCondition<AxisymPointLoadCondition>;

} // namespace Kratos
