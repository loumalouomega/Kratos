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

// External includes

// Project includes
#include "utilities/parallel_utilities.h"
#include "custom_processes/normal_gap_process.h"
#include "containers/model.h"
#include "contact_structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{

/// The connectivities of the division of a geometry in linear geometries, without additional nodes and with the same orientation
const std::vector<std::vector<IndexType>>& LinearGeometriesConnectivities(const SizeType NumberOfNodes, const SizeType Dimension)
{
    static const std::vector<std::vector<IndexType>> line_2 = {{0, 1}};
    static const std::vector<std::vector<IndexType>> line_3 = {{0, 2}, {2, 1}};
    static const std::vector<std::vector<IndexType>> triangle_3 = {{0, 1, 2}};
    static const std::vector<std::vector<IndexType>> quadrilateral_4 = {{0, 1, 2, 3}};
    static const std::vector<std::vector<IndexType>> triangle_6 = {{0, 3, 5}, {3, 1, 4}, {5, 4, 2}, {3, 4, 5}};
    static const std::vector<std::vector<IndexType>> quadrilateral_8 = {{0, 4, 7}, {1, 5, 4}, {2, 6, 5}, {3, 7, 6}, {4, 5, 6}, {4, 6, 7}};
    static const std::vector<std::vector<IndexType>> quadrilateral_9 = {{0, 4, 8, 7}, {4, 1, 5, 8}, {8, 5, 2, 6}, {7, 8, 6, 3}};

    switch (NumberOfNodes) {
        case 2: return line_2;
        case 3: return Dimension == 2 ? line_3 : triangle_3;
        case 4: return quadrilateral_4;
        case 6: return triangle_6;
        case 8: return quadrilateral_8;
        case 9: return quadrilateral_9;
        default: KRATOS_ERROR << "Geometry not supported. Number of nodes: " << NumberOfNodes << std::endl;
    }
}

/// Fills a model part with the nodes and the linear geometries of the conditions of another one
void FillWithLinearGeometries(ModelPart& rOriginModelPart, ModelPart& rDestinationModelPart, IndexType& rConditionId)
{
    const SizeType dimension = rOriginModelPart.GetProcessInfo()[DOMAIN_SIZE];
    rDestinationModelPart.AddNodes(rOriginModelPart.NodesBegin(), rOriginModelPart.NodesEnd());
    std::vector<IndexType> node_ids;
    for (auto& r_condition : rOriginModelPart.Conditions()) {
        const auto& r_geometry = r_condition.GetGeometry();
        for (const auto& r_connectivity : LinearGeometriesConnectivities(r_geometry.size(), dimension)) {
            node_ids.clear();
            for (const IndexType i_node : r_connectivity) {
                node_ids.push_back(r_geometry[i_node].Id());
            }
            const std::string condition_name = node_ids.size() == 2 ? "LineCondition2D2N" : node_ids.size() == 3 ? "SurfaceCondition3D3N" : "SurfaceCondition3D4N";
            auto p_condition = rDestinationModelPart.CreateNewCondition(condition_name, ++rConditionId, node_ids, r_condition.pGetProperties());
            p_condition->AssignFlags(r_condition);
        }
    }
}

} // namespace

template<SizeType TDim, SizeType TNumNodes, SizeType TNumNodesMaster>
void NormalGapProcess<TDim, TNumNodes, TNumNodesMaster>::Execute()
{
    KRATOS_TRY

    if constexpr (IsQuadratic) {
        ExecuteOnLinearGeometries();
    } else {
        // We get the process info
        const ProcessInfo& r_process_info = mrMasterModelPart.GetRootModelPart().GetProcessInfo();

        // Iterate over the nodes
        auto& r_nodes_array_master = mrMasterModelPart.Nodes();
        auto& r_nodes_array_slave = mrSlaveModelPart.Nodes();

        // We set the auxiliary Coordinates
        const array_1d<double, 3> zero_array = ZeroVector(3);
        block_for_each(r_nodes_array_master, [&](Node& rNode) {
            if (mSearchOrientation) {
                rNode.SetValue(AUXILIAR_COORDINATES, rNode.Coordinates());
            } else {
                rNode.SetValue(AUXILIAR_COORDINATES, zero_array);
            }
        });
        block_for_each(r_nodes_array_slave, [&](Node& rNode) {
            if (!mSearchOrientation) {
                rNode.SetValue(AUXILIAR_COORDINATES, rNode.Coordinates());
            } else {
                rNode.SetValue(AUXILIAR_COORDINATES, zero_array);
            }
        });

        // Switch MASTER/SLAVE
        if (!mSearchOrientation) {
            SwitchFlagNodes(r_nodes_array_master);
            SwitchFlagNodes(r_nodes_array_slave);
        }

        // We set the mapper parameters
        Parameters mapping_parameters = Parameters(R"({"distance_threshold" : 1.0e24,"update_interface" : false, "remove_isolated_conditions" : true, "origin_variable_historical" : false, "destination_variable_historical" : false, "zero_tolerance_factor" : 1.0e0, "consider_tessellation" : false})" );
        if (r_process_info.Has(DISTANCE_THRESHOLD)) {
            mapping_parameters["distance_threshold"].SetDouble(r_process_info[DISTANCE_THRESHOLD]);
        }
        if (r_process_info.Has(ZERO_TOLERANCE_FACTOR)) {
            mapping_parameters["zero_tolerance_factor"].SetDouble(r_process_info[ZERO_TOLERANCE_FACTOR]);
        }
        const auto& r_properties = mrSlaveModelPart.Conditions().begin()->GetProperties();
        if (r_properties.Has(CONSIDER_TESSELLATION)) {
            mapping_parameters["consider_tessellation"].SetBool(r_properties[CONSIDER_TESSELLATION]);
        }
        MapperType mapper(mrMasterModelPart, mrSlaveModelPart, AUXILIAR_COORDINATES, mapping_parameters);
        mapper.Execute();

        // Switch again MASTER/SLAVE
        if (!mSearchOrientation) {
            SwitchFlagNodes(r_nodes_array_master);
            SwitchFlagNodes(r_nodes_array_slave);
        }

        // We compute now the normal gap and set the nodes under certain threshold as active
        ComputeNormalGap(r_nodes_array_master);
        ComputeNormalGap(r_nodes_array_slave);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, SizeType TNumNodesMaster>
void NormalGapProcess<TDim, TNumNodes, TNumNodesMaster>::ExecuteOnLinearGeometries()
{
    KRATOS_TRY

    if constexpr (IsQuadratic) {
        // The nodes are shared with the original model parts
        Model auxiliary_model;
        ModelPart& r_auxiliary_model_part = auxiliary_model.CreateModelPart("LinearInterface");
        r_auxiliary_model_part.SetNodalSolutionStepVariablesList(mrMasterModelPart.pGetNodalSolutionStepVariablesList());
        r_auxiliary_model_part.SetProcessInfo(mrMasterModelPart.GetRootModelPart().pGetProcessInfo());
        ModelPart& r_master_model_part = r_auxiliary_model_part.CreateSubModelPart("Master");
        ModelPart& r_slave_model_part = r_auxiliary_model_part.CreateSubModelPart("Slave");

        IndexType condition_id = 0;
        FillWithLinearGeometries(mrMasterModelPart, r_master_model_part, condition_id);
        FillWithLinearGeometries(mrSlaveModelPart, r_slave_model_part, condition_id);

        // The number of nodes of the linear geometries, see LinearGeometriesConnectivities
        constexpr SizeType num_nodes = TDim == 2 ? 2 : TNumNodes == 9 ? 4 : 3;
        constexpr SizeType num_nodes_master = TDim == 2 ? 2 : (TNumNodesMaster == 9 || TNumNodesMaster == 4) ? 4 : 3;
        NormalGapProcess<TDim, num_nodes, num_nodes_master>(r_master_model_part, r_slave_model_part, mSearchOrientation).Execute();
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, SizeType TNumNodesMaster>
void NormalGapProcess<TDim, TNumNodes, TNumNodesMaster>::ComputeNormalGap(NodesArrayType& rNodes)
{
    KRATOS_TRY

    struct auxiliary {array_1d<double, 3> normal, auxiliary_coordinates, components_gap; double gap = 0.0; };
    block_for_each(rNodes, auxiliary(), [this](Node& rNode, auxiliary& aux) {
        if (rNode.Is(SLAVE) == this->mSearchOrientation) {
            // We compute the gap
            noalias(aux.normal) = rNode.FastGetSolutionStepValue(NORMAL);
            noalias(aux.auxiliary_coordinates) = rNode.GetValue(AUXILIAR_COORDINATES);
            noalias(aux.components_gap) = ( rNode.Coordinates() - aux.auxiliary_coordinates);
            aux.gap = inner_prod(aux.components_gap, - aux.normal);

            // We activate if the node is close enough
            if (norm_2(aux.auxiliary_coordinates) > ZeroTolerance)
                rNode.SetValue(NORMAL_GAP, aux.gap);
        } else {
            rNode.SetValue(NORMAL_GAP, 0.0);
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template class NormalGapProcess<2, 2>;
template class NormalGapProcess<3, 3>;
template class NormalGapProcess<3, 4>;
template class NormalGapProcess<3, 3, 4>;
template class NormalGapProcess<3, 4, 3>;
template class NormalGapProcess<2, 3>;
template class NormalGapProcess<2, 3, 2>;
template class NormalGapProcess<3, 6>;
template class NormalGapProcess<3, 6, 3>;
template class NormalGapProcess<3, 8>;
template class NormalGapProcess<3, 8, 4>;
template class NormalGapProcess<3, 9>;
template class NormalGapProcess<3, 9, 4>;

}  // namespace Kratos.
