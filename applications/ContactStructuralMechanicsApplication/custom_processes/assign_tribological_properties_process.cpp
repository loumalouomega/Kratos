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
#include <algorithm>
#include <limits>
#include <typeinfo>
#include <unordered_map>

// External includes

// Project includes
#include "containers/model.h"
#include "utilities/exact_mortar_segmentation_utility.h"
#include "utilities/geometrical_projection_utilities.h"
#include "utilities/parallel_utilities.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/tabulated_coulomb_frictional_law.h"
#include "custom_processes/assign_tribological_properties_process.h"

namespace Kratos
{

namespace
{
using GeometryType = Geometry<Node>;

/**
 * @brief This method computes the integral of the shape functions of the slave in the overlap with the master
 * @param rSlaveGeometry The slave geometry
 * @param rMasterGeometry The master geometry
 * @return The integral for each slave node, zero if there is no overlap
 */
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
Vector CalculateOverlapWeights(
    const GeometryType& rSlaveGeometry,
    const GeometryType& rMasterGeometry
    )
{
    Vector weights = ZeroVector(TNumNodes);
    Point center_local;
    const array_1d<double, 3> slave_normal = rSlaveGeometry.UnitNormal(rSlaveGeometry.PointLocalCoordinates(center_local, rSlaveGeometry.Center()));
    const array_1d<double, 3> master_normal = rMasterGeometry.UnitNormal(rMasterGeometry.PointLocalCoordinates(center_local, rMasterGeometry.Center()));
    if (inner_prod(slave_normal, master_normal) >= 0.0) return weights; // The surfaces do not face each other

    ExactMortarIntegrationUtility<TDim, TNumNodes, false, TNumNodesMaster> integration_utility;
    typename ExactMortarIntegrationUtility<TDim, TNumNodes, false, TNumNodesMaster>::ConditionArrayListType segments;
    if (integration_utility.GetExactIntegration(rSlaveGeometry, slave_normal, rMasterGeometry, master_normal, segments)) {
        Vector N;
        for (const auto& r_segment : segments) { // Lines (2D) or triangles (3D), with the local coordinates of the slave
            std::array<array_1d<double, 3>, TDim> points;
            array_1d<double, 3> local_center = ZeroVector(3);
            for (std::size_t i_point = 0; i_point < TDim; ++i_point) {
                rSlaveGeometry.GlobalCoordinates(points[i_point], r_segment[i_point].Coordinates());
                noalias(local_center) += r_segment[i_point].Coordinates()/static_cast<double>(TDim);
            }
            double area = 0.0;
            if constexpr (TDim == 2) {
                area = norm_2(points[1] - points[0]);
            } else {
                area = 0.5 * norm_2(MathUtils<double>::CrossProduct(array_1d<double, 3>(points[1] - points[0]), array_1d<double, 3>(points[2] - points[0])));
            }
            rSlaveGeometry.ShapeFunctionsValues(N, local_center);
            noalias(weights) += area * N;
        }
    }
    return weights;
}

/**
 * @brief This method calls the previous one with the corresponding number of nodes
 */
Vector CalculateOverlapWeights(
    const GeometryType& rSlaveGeometry,
    const GeometryType& rMasterGeometry
    )
{
    const std::size_t number_of_nodes = rSlaveGeometry.size();
    const std::size_t number_of_nodes_master = rMasterGeometry.size();
    if (number_of_nodes == 2 && number_of_nodes_master == 2) return CalculateOverlapWeights<2, 2, 2>(rSlaveGeometry, rMasterGeometry);
    if (number_of_nodes == 3 && number_of_nodes_master == 3) return CalculateOverlapWeights<3, 3, 3>(rSlaveGeometry, rMasterGeometry);
    if (number_of_nodes == 4 && number_of_nodes_master == 4) return CalculateOverlapWeights<3, 4, 4>(rSlaveGeometry, rMasterGeometry);
    if (number_of_nodes == 3 && number_of_nodes_master == 4) return CalculateOverlapWeights<3, 3, 4>(rSlaveGeometry, rMasterGeometry);
    if (number_of_nodes == 4 && number_of_nodes_master == 3) return CalculateOverlapWeights<3, 4, 3>(rSlaveGeometry, rMasterGeometry);
    KRATOS_ERROR << "The overlap of geometries with " << number_of_nodes << " and " << number_of_nodes_master << " nodes is not implemented" << std::endl;
}

/**
 * @brief This method looks for the point of a face closest to a node
 * @param rNode The node
 * @param rFace The face
 * @param rN The shape functions of the face in the point
 * @return The distance between the node and the point
 */
double CalculateClosestPoint(
    const Node& rNode,
    const GeometryType& rFace,
    Vector& rN
    )
{
    const Point center = rFace.Center();
    Point local_coordinates;
    const array_1d<double, 3> normal = rFace.UnitNormal(rFace.PointLocalCoordinates(local_coordinates, center));
    double distance;
    const Point projected_point = GeometricalProjectionUtilities::FastProject(center, rNode, normal, distance);
    rFace.PointLocalCoordinates(local_coordinates, projected_point);

    // The projection can be out of the face
    const bool is_triangle = rFace.GetGeometryFamily() == GeometryData::KratosGeometryFamily::Kratos_Triangle;
    if (!is_triangle) {
        for (std::size_t i_dim = 0; i_dim < rFace.LocalSpaceDimension(); ++i_dim) local_coordinates[i_dim] = std::clamp(local_coordinates[i_dim], -1.0, 1.0);
    }
    rFace.ShapeFunctionsValues(rN, local_coordinates);
    if (is_triangle) {
        for (double& r_value : rN) r_value = std::max(r_value, 0.0);
        rN /= sum(rN);
    }

    array_1d<double, 3> closest_point = ZeroVector(3);
    for (std::size_t i_node = 0; i_node < rFace.size(); ++i_node) noalias(closest_point) += rN[i_node] * rFace[i_node].Coordinates();
    return norm_2(closest_point - rNode.Coordinates());
}

/**
 * @brief This method returns the name of a surface, for the messages
 */
std::string SurfaceName(
    const std::string& rMaterial,
    const std::string& rState
    )
{
    return (rMaterial == "" ? "a material without name" : "\"" + rMaterial + "\"") + (rState == "" ? "" : " (" + rState + ")");
}
} // namespace

/***********************************************************************************/
/***********************************************************************************/

bool AssignTribologicalPropertiesProcess::TribologicalPair::IsConstant() const
{
    return std::all_of(ParameterValues.begin(), ParameterValues.end(), [](const auto& rParameter) {return rParameter.second.IsConstant();});
}

/***********************************************************************************/
/***********************************************************************************/

bool AssignTribologicalPropertiesProcess::TribologicalPair::IsAttached() const
{
    return std::any_of(ParameterValues.begin(), ParameterValues.end(), [](const auto& rParameter) {return rParameter.second.IsAttached();});
}

/***********************************************************************************/
/***********************************************************************************/

AssignTribologicalPropertiesProcess::AssignTribologicalPropertiesProcess(
    ModelPart& rModelPart,
    Parameters ThisParameters
    ) : mrModelPart(rModelPart),
        mParameters(ThisParameters)
{
    KRATOS_TRY;

    mParameters.ValidateAndAssignDefaults(GetDefaultParameters());

    // The pairs
    for (IndexType i_pair = 0; i_pair < mParameters["tribological_pairs"].size(); ++i_pair) {
        AddPair(mParameters["tribological_pairs"][i_pair], false);
    }
    if (mParameters["default_pair"].begin() != mParameters["default_pair"].end()) AddPair(mParameters["default_pair"], true);
    KRATOS_ERROR_IF(mPairs.empty()) << "There are not any tribological pairs defined" << std::endl;

    // The parameters of all the laws. The friction coefficient is always stored
    mParameterVariables.push_back(&FRICTION_COEFFICIENT);
    for (const auto& r_pair : mPairs) {
        for (const auto* p_variable : r_pair.pLaw->GetParameterVariables()) {
            if (std::find(mParameterVariables.begin(), mParameterVariables.end(), p_variable) == mParameterVariables.end()) mParameterVariables.push_back(p_variable);
        }
    }

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::AddPair(
    Parameters Settings,
    const bool IsDefault
    )
{
    KRATOS_TRY;

    const Parameters default_parameters(R"(
    {
        "materials"      : [],
        "surface_states" : ["", ""],
        "frictional_law" : "Coulomb",
        "parameters"     : {},
        "table"          : {}
    })");
    Settings.ValidateAndAssignDefaults(default_parameters);

    TribologicalPair pair;
    pair.IsDefault = IsDefault;
    if (IsDefault) {
        KRATOS_ERROR_IF(Settings["materials"].size() > 0) << "The default pair is considered for the materials without definition, so it cannot have \"materials\"" << std::endl;
    } else {
        const auto materials = Settings["materials"].GetStringArray();
        const auto states = Settings["surface_states"].GetStringArray();
        KRATOS_ERROR_IF(materials.size() != 2 || states.size() != 2) << "A tribological pair needs two \"materials\" and two \"surface_states\". Given: " << Settings.PrettyPrintJsonString() << std::endl;
        for (IndexType i = 0; i < 2; ++i) {
            KRATOS_ERROR_IF(materials[i] == "") << "The name of a material is empty in: " << Settings.PrettyPrintJsonString() << std::endl;
            KRATOS_ERROR_IF(states[i] != "" && !mParameters["surface_states"].Has(states[i])) << "The surface state \"" << states[i] << "\" is not defined in \"surface_states\"" << std::endl;
            pair.Surfaces[i] = Surface{materials[i], states[i]};
        }
    }

    // The law can be given with or without the suffix
    std::string law_name = Settings["frictional_law"].GetString();
    if (!KratosComponents<FrictionalLaw>::Has(law_name)) law_name += "FrictionalLaw";
    KRATOS_ERROR_IF_NOT(KratosComponents<FrictionalLaw>::Has(law_name)) << "The frictional law \"" << Settings["frictional_law"].GetString() << "\" is not registered" << std::endl;
    pair.pLaw = KratosComponents<FrictionalLaw>::Get(law_name).Clone();

    // The table is not a parameter, but part of the law. Its values can be scaled with the friction coefficient
    const bool is_tabulated = typeid(*pair.pLaw) == typeid(TabulatedCoulombFrictionalLaw);
    KRATOS_ERROR_IF(is_tabulated != (Settings["table"].begin() != Settings["table"].end())) << "TabulatedCoulombFrictionalLaw needs a \"table\", and it is the only law which has it. Given: " << Settings.PrettyPrintJsonString() << std::endl;
    if (is_tabulated) {
        pair.pLaw = Kratos::make_shared<TabulatedCoulombFrictionalLaw>(Settings["table"]);
        if (!Settings["parameters"].Has("FRICTION_COEFFICIENT")) Settings["parameters"].AddDouble("FRICTION_COEFFICIENT", 1.0);
    }

    // The parameters
    const auto law_variables = pair.pLaw->GetParameterVariables();
    Properties properties(0);
    for (auto it_parameter = Settings["parameters"].begin(); it_parameter != Settings["parameters"].end(); ++it_parameter) {
        const std::string name = it_parameter.name();
        const auto it_variable = std::find_if(law_variables.begin(), law_variables.end(), [&name](const Variable<double>* pVariable) {return pVariable->Name() == name;});
        KRATOS_ERROR_IF(it_variable == law_variables.end()) << "\"" << name << "\" is not a parameter of " << pair.pLaw->Info() << std::endl;
        pair.ParameterValues.push_back({*it_variable, TribologicalValue(*it_parameter)});
        if (pair.ParameterValues.back().second.IsConstant()) properties.SetValue(**it_variable, pair.ParameterValues.back().second.Evaluate(Location(), Location(), 0.0));
    }
    if (pair.IsConstant()) pair.pLaw->Check(properties, mrModelPart.GetProcessInfo()); // NOTE: If they are not constant they are checked each time they are evaluated

    mPairs.push_back(pair);

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

const Parameters AssignTribologicalPropertiesProcess::GetDefaultParameters() const
{
    return Parameters(R"(
    {
        "surface_states"     : {},
        "tribological_pairs" : [],
        "default_pair"       : {},
        "materials"          : []
    })");
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::AssignMaterialNames() const
{
    // NOTE: The Ids of the properties are not considered, as InterfacePreprocessCondition changes them
    Model& r_model = mrModelPart.GetModel();
    for (IndexType i = 0; i < mParameters["materials"].size(); ++i) {
        const Parameters material = mParameters["materials"][i];
        if (!material.Has("Material") || !material["Material"].Has("name")) continue;
        const std::string name = material["Material"]["name"].GetString();
        const auto model_part_names = material.Has("model_part_name_list") ? material["model_part_name_list"].GetStringArray() : std::vector<std::string>{material["model_part_name"].GetString()};
        for (const auto& r_model_part_name : model_part_names) {
            ModelPart& r_model_part = r_model.GetModelPart(r_model_part_name);
            Properties::Pointer p_properties = r_model_part.NumberOfElements() > 0 ? r_model_part.ElementsBegin()->pGetProperties() : (r_model_part.NumberOfConditions() > 0 ? r_model_part.ConditionsBegin()->pGetProperties() : nullptr);
            if (p_properties != nullptr && !p_properties->Has(IDENTIFIER)) p_properties->SetValue(IDENTIFIER, name);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::IdentifySurfaces()
{
    KRATOS_TRY;

    mSurfaces.clear();
    mMatches.clear();
    mMatchesIndexes.clear();

    ModelPart& r_contact_model_part = mrModelPart.GetSubModelPart("Contact");

    // The elements which contain each node of the contact surfaces
    std::unordered_map<IndexType, std::vector<const Element*>> nodal_elements;
    for (const auto& r_node : r_contact_model_part.Nodes()) nodal_elements[r_node.Id()];
    for (const auto& r_element : mrModelPart.Elements()) {
        for (const auto& r_node : r_element.GetGeometry()) {
            const auto it_node = nodal_elements.find(r_node.Id());
            if (it_node != nodal_elements.end()) it_node->second.push_back(&r_element);
        }
    }

    // The regions with a given state
    std::vector<std::pair<std::string, const ModelPart*>> regions;
    for (auto it_state = mParameters["surface_states"].begin(); it_state != mParameters["surface_states"].end(); ++it_state) {
        for (const auto& r_model_part_name : it_state->GetStringArray()) {
            regions.push_back({it_state.name(), &mrModelPart.GetModel().GetModelPart(r_model_part_name)});
        }
    }

    for (auto& r_condition : r_contact_model_part.Conditions()) {
        auto& r_geometry = r_condition.GetGeometry();
        Surface surface;

        // The material is the one of the element with all the nodes of the condition. It can be an element with more nodes, as the quadratic faces are divided
        const Properties* p_properties = &r_condition.GetProperties();
        for (const auto* p_element : nodal_elements[r_geometry[0].Id()]) {
            const auto& r_element_geometry = p_element->GetGeometry();
            const bool is_parent = std::all_of(r_geometry.begin(), r_geometry.end(), [&r_element_geometry](const Node& rNode) {
                return std::any_of(r_element_geometry.begin(), r_element_geometry.end(), [&rNode](const Node& rElementNode) {return rElementNode.Id() == rNode.Id();});
            });
            if (is_parent) {
                p_properties = &p_element->GetProperties();
                break;
            }
        }
        if (p_properties->Has(IDENTIFIER)) surface.Material = p_properties->GetValue(IDENTIFIER);

        // The state
        for (const auto& r_region : regions) {
            if (std::all_of(r_geometry.begin(), r_geometry.end(), [&r_region](const Node& rNode) {return r_region.second->HasNode(rNode.Id());})) {
                KRATOS_ERROR_IF(surface.State != "" && surface.State != r_region.first) << "The condition " << r_condition.Id() << " has two different surface states: " << surface.State << " and " << r_region.first << std::endl;
                surface.State = r_region.first;
            }
        }

        const auto it_surface = std::find_if(mSurfaces.begin(), mSurfaces.end(), [&surface](const Surface& rSurface) {return rSurface.Material == surface.Material && rSurface.State == surface.State;});
        r_geometry.SetValue(TRIBOLOGICAL_SURFACE, static_cast<int>(it_surface - mSurfaces.begin()) + 1);
        if (it_surface == mSurfaces.end()) mSurfaces.push_back(surface);
    }

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

AssignTribologicalPropertiesProcess::IndexType AssignTribologicalPropertiesProcess::FindPair(
    const Surface& rSurface1,
    const Surface& rSurface2
    ) const
{
    const auto is_valid = [](const Surface& rDefinition, const Surface& rSurface) {
        return rDefinition.Material == rSurface.Material && (rDefinition.State == "" || rDefinition.State == rSurface.State);
    };

    IndexType best_pair = mPairs.size();
    IndexType default_pair = mPairs.size();
    int best_number_of_states = -1;
    bool is_ambiguous = false;
    for (IndexType i_pair = 0; i_pair < mPairs.size(); ++i_pair) {
        const auto& r_pair = mPairs[i_pair];
        if (r_pair.IsDefault) {
            default_pair = i_pair;
        } else if ((is_valid(r_pair.Surfaces[0], rSurface1) && is_valid(r_pair.Surfaces[1], rSurface2)) || (is_valid(r_pair.Surfaces[0], rSurface2) && is_valid(r_pair.Surfaces[1], rSurface1))) {
            const int number_of_states = static_cast<int>(r_pair.Surfaces[0].State != "") + static_cast<int>(r_pair.Surfaces[1].State != "");
            if (number_of_states > best_number_of_states) {
                best_pair = i_pair;
                best_number_of_states = number_of_states;
                is_ambiguous = false;
            } else if (number_of_states == best_number_of_states) {
                is_ambiguous = true;
            }
        }
    }
    KRATOS_ERROR_IF(is_ambiguous) << "There are several tribological pairs, equally specific, for " << SurfaceName(rSurface1.Material, rSurface1.State) << " and " << SurfaceName(rSurface2.Material, rSurface2.State) << std::endl;

    return best_pair < mPairs.size() ? best_pair : default_pair;
}

/***********************************************************************************/
/***********************************************************************************/

AssignTribologicalPropertiesProcess::IndexType AssignTribologicalPropertiesProcess::GetMatchIndex(
    const IndexType SlaveSurface,
    const IndexType MasterSurface
    )
{
    const auto it_match = mMatchesIndexes.find({SlaveSurface, MasterSurface});
    if (it_match != mMatchesIndexes.end()) return it_match->second;

    const auto& r_slave_surface = mSurfaces[SlaveSurface];
    const auto& r_master_surface = mSurfaces[MasterSurface];
    const IndexType pair_index = FindPair(r_slave_surface, r_master_surface);
    KRATOS_ERROR_IF(pair_index == mPairs.size()) << "There is no tribological pair, nor a default one, for " << SurfaceName(r_slave_surface.Material, r_slave_surface.State) << " and " << SurfaceName(r_master_surface.Material, r_master_surface.State) << std::endl;

    mMatches.push_back(SurfaceMatch{pair_index, SlaveSurface, MasterSurface});
    mMatchesIndexes[{SlaveSurface, MasterSurface}] = mMatches.size() - 1;
    return mMatches.size() - 1;
}

/***********************************************************************************/
/***********************************************************************************/

bool AssignTribologicalPropertiesProcess::IsFrictionless() const
{
    const Node auxiliary_node(1, 0.0, 0.0, 0.0); // Without data, so only the properties are considered
    return std::all_of(mPairs.begin(), mPairs.end(), [&](const TribologicalPair& rPair) {
        if (!rPair.IsConstant()) return false;
        Properties properties(0);
        for (const auto& r_parameter : rPair.ParameterValues) {
            properties.SetValue(*r_parameter.first, r_parameter.second.Evaluate(Location(), Location(), 0.0));
        }
        return rPair.pLaw->IsFrictionless(auxiliary_node, &properties, mrModelPart.GetProcessInfo());
    });
}

/***********************************************************************************/
/***********************************************************************************/

Vector AssignTribologicalPropertiesProcess::EvaluateParameters(
    const TribologicalPair& rPair,
    const Location& rSlave,
    const Location& rMaster
    ) const
{
    const ProcessInfo& r_process_info = mrModelPart.GetProcessInfo();
    const double time = r_process_info.Has(TIME) ? r_process_info.GetValue(TIME) : 0.0;
    Vector values = ZeroVector(mParameterVariables.size());
    for (const auto& r_parameter : rPair.ParameterValues) {
        const auto it_variable = std::find(mParameterVariables.begin(), mParameterVariables.end(), r_parameter.first);
        values[it_variable - mParameterVariables.begin()] = r_parameter.second.Evaluate(rSlave, rMaster, time);
    }
    if (!rPair.IsConstant()) {
        Properties properties(0);
        for (const auto& r_parameter : rPair.ParameterValues) {
            const auto it_variable = std::find(mParameterVariables.begin(), mParameterVariables.end(), r_parameter.first);
            properties.SetValue(*r_parameter.first, values[it_variable - mParameterVariables.begin()]);
        }
        rPair.pLaw->Check(properties, r_process_info);
    }
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::AssignToNode(
    Node& rNode,
    const TribologicalPair& rPair,
    const Vector& rValues
    ) const
{
    rNode.SetValue(FRICTIONAL_LAW, rPair.pLaw);
    for (IndexType i = 0; i < mParameterVariables.size(); ++i) {
        rNode.SetValue(*mParameterVariables[i], rValues[i]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::ExecuteInitialize()
{
    KRATOS_TRY;

    AssignMaterialNames();
    IdentifySurfaces();

    // The search needs to know which nodes have friction before the first pairing, so they have the first law defined between their surface and any other surface of the same contact pair
    // NOTE: If there is not any, the nodes are left without friction. There will be an error if they are paired
    for (auto& r_sub_model_part : mrModelPart.GetSubModelPart("Contact").SubModelParts()) {
        std::vector<int> surfaces;
        for (const auto& r_condition : r_sub_model_part.Conditions()) {
            const int surface = r_condition.GetGeometry().GetValue(TRIBOLOGICAL_SURFACE);
            if (std::find(surfaces.begin(), surfaces.end(), surface) == surfaces.end()) surfaces.push_back(surface);
        }
        std::map<int, IndexType> initial_pairs;
        for (const int surface : surfaces) {
            auto& r_pair_index = initial_pairs[surface];
            r_pair_index = mPairs.size();
            for (const int other_surface : surfaces) {
                if (r_pair_index == mPairs.size() && (surface != other_surface || surfaces.size() == 1)) r_pair_index = FindPair(mSurfaces[surface - 1], mSurfaces[other_surface - 1]);
            }
            if (r_pair_index == mPairs.size()) r_pair_index = FindPair(mSurfaces[surface - 1], mSurfaces[surface - 1]);
        }
        for (auto& r_condition : r_sub_model_part.Conditions()) {
            const int surface = r_condition.GetGeometry().GetValue(TRIBOLOGICAL_SURFACE);
            const IndexType pair_index = initial_pairs[surface];
            if (pair_index < mPairs.size()) {
                const auto& r_pair = mPairs[pair_index];
                for (auto& r_node : r_condition.GetGeometry()) {
                    if (r_node.Is(SLAVE) || r_node.IsNot(MASTER)) AssignToNode(r_node, r_pair, EvaluateParameters(r_pair, Location{&mSurfaces[surface - 1], {{&r_node, 1.0}}}, Location()));
                }
            }
        }
    }

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::ExecuteInitializeSolutionStep()
{
    Execute();
}

/***********************************************************************************/
/***********************************************************************************/

void AssignTribologicalPropertiesProcess::Execute()
{
    KRATOS_TRY;

    if (!mrModelPart.HasSubModelPart("ComputingContact")) return;

    // The pairings of each slave node
    std::unordered_map<IndexType, IndexType> nodes_indexes;
    std::vector<NodalPairings> nodal_pairings;
    for (auto& r_condition : mrModelPart.GetSubModelPart("ComputingContact").Conditions()) {
        auto& r_geometry = r_condition.GetGeometry();
        if (r_geometry.NumberOfGeometryParts() < 2 || (r_condition.IsDefined(ACTIVE) && r_condition.IsNot(ACTIVE))) continue;
        auto& r_slave_geometry = r_geometry.GetGeometryPart(0);
        const int slave_surface = r_slave_geometry.GetValue(TRIBOLOGICAL_SURFACE);
        const int master_surface = r_geometry.GetGeometryPart(1).GetValue(TRIBOLOGICAL_SURFACE);
        KRATOS_ERROR_IF(slave_surface == 0 || master_surface == 0) << "The surfaces of the condition " << r_condition.Id() << " have not been identified. ExecuteInitialize must be called before" << std::endl;
        const IndexType match_index = GetMatchIndex(slave_surface - 1, master_surface - 1);
        for (auto& r_node : r_slave_geometry) {
            const auto it_node = nodes_indexes.try_emplace(r_node.Id(), nodal_pairings.size()).first;
            if (it_node->second == nodal_pairings.size()) nodal_pairings.push_back(NodalPairings{&r_node, {}});
            nodal_pairings[it_node->second].Pairings.push_back({match_index, &r_condition});
        }
    }

    // The data of each match in a node
    struct NodalMatch
    {
        IndexType Index = 0;                                       /// The index of the match
        double Overlap = 0.0;                                      /// The overlap with the conditions of the node
        double Distance = std::numeric_limits<double>::max();      /// The distance to the closest master condition
        Location Master;                                           /// The closest point of the master surface
    };

    // NOTE: Each thread needs its own copy of the pairs, as the functions have an internal state
    block_for_each(nodal_pairings, mPairs, [&](NodalPairings& rNodalPairings, std::vector<TribologicalPair>& rPairs) {
        Node& r_node = *rNodalPairings.pNode;
        const auto& r_pairings = rNodalPairings.Pairings;

        // Usually there is only one match, so the overlap is not needed. The closest point of the master is only needed if something is attached to it
        const IndexType first_index = r_pairings[0].first;
        const bool is_unique = std::all_of(r_pairings.begin(), r_pairings.end(), [&first_index](const auto& rPairing) {return rPairing.first == first_index;});
        std::vector<NodalMatch> nodal_matches;
        Vector N;
        for (const auto& r_pairing : r_pairings) {
            auto it_match = std::find_if(nodal_matches.begin(), nodal_matches.end(), [&r_pairing](const NodalMatch& rMatch) {return rMatch.Index == r_pairing.first;});
            if (it_match == nodal_matches.end()) {
                nodal_matches.push_back(NodalMatch());
                it_match = nodal_matches.end() - 1;
                it_match->Index = r_pairing.first;
                it_match->Master.pSurface = &mSurfaces[mMatches[r_pairing.first].MasterSurface];
            }
            const auto& r_slave_geometry = r_pairing.second->GetGeometry().GetGeometryPart(0);
            const auto& r_master_geometry = r_pairing.second->GetGeometry().GetGeometryPart(1);
            if (!is_unique) {
                const Vector weights = CalculateOverlapWeights(r_slave_geometry, r_master_geometry);
                for (IndexType i_node = 0; i_node < r_slave_geometry.size(); ++i_node) {
                    if (r_slave_geometry[i_node].Id() == r_node.Id()) it_match->Overlap += weights[i_node];
                }
            }
            if (!is_unique || rPairs[mMatches[r_pairing.first].PairIndex].IsAttached()) {
                const double distance = CalculateClosestPoint(r_node, r_master_geometry, N);
                if (distance < it_match->Distance) {
                    it_match->Distance = distance;
                    it_match->Master.NodesWeights.clear();
                    for (IndexType i_node = 0; i_node < r_master_geometry.size(); ++i_node) it_match->Master.NodesWeights.push_back({&r_master_geometry[i_node], N[i_node]});
                }
            }
        }

        const auto evaluate = [&](const NodalMatch& rMatch) {
            const auto& r_match = mMatches[rMatch.Index];
            return EvaluateParameters(rPairs[r_match.PairIndex], Location{&mSurfaces[r_match.SlaveSurface], {{&r_node, 1.0}}}, rMatch.Master);
        };

        // The law is the one of the biggest overlap, or the closest one if there is no overlap
        const auto& r_main_match = *std::max_element(nodal_matches.begin(), nodal_matches.end(), [](const NodalMatch& rFirst, const NodalMatch& rSecond) {
            return rFirst.Overlap < rSecond.Overlap || (rFirst.Overlap == rSecond.Overlap && rFirst.Distance > rSecond.Distance);
        });
        const auto& r_main_pair = rPairs[mMatches[r_main_match.Index].PairIndex];
        if (r_main_match.Overlap <= 0.0) {
            AssignToNode(r_node, r_main_pair, evaluate(r_main_match));
            return;
        }

        // The average of the parameters
        Vector values = ZeroVector(mParameterVariables.size());
        double total_overlap = 0.0;
        for (const auto& r_match : nodal_matches) {
            const auto& r_pair = rPairs[mMatches[r_match.Index].PairIndex];
            if (r_match.Overlap > 0.0 && (r_pair.pLaw == r_main_pair.pLaw || (typeid(*r_pair.pLaw) == typeid(*r_main_pair.pLaw) && typeid(*r_pair.pLaw) != typeid(TabulatedCoulombFrictionalLaw)))) { // NOTE: The tables cannot be averaged
                noalias(values) += r_match.Overlap * evaluate(r_match);
                total_overlap += r_match.Overlap;
            }
        }
        AssignToNode(r_node, r_main_pair, values/total_overlap);
    });

    KRATOS_CATCH("");
}

}  // namespace Kratos.
