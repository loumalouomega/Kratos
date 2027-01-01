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
#include "containers/model.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/paired_condition.h"
#include "custom_processes/assign_tribological_properties_process.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

namespace
{
/// The name of the material identified in a condition, checking the friction with the materials A, B and C
double InitialFriction(const Condition& rCondition)
{
    return rCondition.GetGeometry()[0].GetValue(FRICTION_COEFFICIENT);
}

/// Two faces, one of each material, below a slave face which covers a part of each one. The normals are vertical
ModelPart& CreateTwoMasters(
    Model& rModel,
    const IndexType NumberOfNodes,
    const IndexType NumberOfNodesMaster,
    const double Position
    )
{
    auto& r_model_part = rModel.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(NORMAL); // Used in 2D to compute the overlap
    auto& r_sub_model_part = r_model_part.CreateSubModelPart("Contact").CreateSubModelPart("ContactSub0");
    auto& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");
    std::vector<Properties::Pointer> properties;
    for (const std::string name : {"A", "B", "C"}) {
        properties.push_back(r_model_part.CreateNewProperties(properties.size() + 1));
        properties.back()->SetValue(IDENTIFIER, name);
    }
    IndexType node_id = 0, condition_id = 0;
    const bool is_2d = NumberOfNodes == 2;
    const auto create_faces = [&](const double X, const double Z, const IndexType Size, const bool IsSlave, Properties::Pointer pProperties) {
        // The square [X, X + 1] x [0, 1]. The normal goes up in the masters and down in the slave
        std::vector<Node::Pointer> nodes;
        for (const auto& r_coordinates : std::vector<std::array<double, 2>>{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}}) {
            if (is_2d && r_coordinates[1] > 0.0) break;
            nodes.push_back(is_2d ? r_sub_model_part.CreateNewNode(++node_id, X + r_coordinates[0], Z, 0.0) : r_sub_model_part.CreateNewNode(++node_id, X + r_coordinates[0], r_coordinates[1], Z));
        }
        for (auto& rp_node : nodes) rp_node->FastGetSolutionStepValue(NORMAL)[is_2d ? 1 : 2] = IsSlave ? -1.0 : 1.0;
        if (is_2d ? !IsSlave : IsSlave) std::reverse(nodes.begin(), nodes.end());
        std::vector<Condition::Pointer> conditions;
        const auto create = [&](const std::string& rName, const std::vector<IndexType>& rIndexes) {
            Condition::NodesArrayType geometry;
            for (const IndexType i : rIndexes) geometry.push_back(nodes[i]);
            conditions.push_back(KratosComponents<Condition>::Get(rName).Create(++condition_id, geometry, pProperties));
            r_sub_model_part.AddCondition(conditions.back());
        };
        if (is_2d) create("LineCondition2D2N", {0, 1});
        else if (Size == 4) create("SurfaceCondition3D4N", {0, 1, 2, 3});
        else for (const auto& r_indexes : std::vector<std::vector<IndexType>>{{0, 1, 2}, {0, 2, 3}}) create("SurfaceCondition3D3N", r_indexes);
        return conditions;
    };
    auto masters = create_faces(0.0, 0.0, NumberOfNodesMaster, false, properties[0]);
    for (auto& rp_condition : create_faces(1.0, 0.0, NumberOfNodesMaster, false, properties[1])) masters.push_back(rp_condition);
    const auto slaves = create_faces(Position, 0.001, NumberOfNodes, true, properties[2]);
    for (const auto& rp_slave : slaves) {
        for (const auto& rp_master : masters) {
            r_computing_model_part.AddCondition(Kratos::make_intrusive<PairedCondition>(++condition_id, rp_slave->pGetGeometry(), properties[2], rp_master->pGetGeometry()));
        }
    }
    return r_model_part;
}

const std::string two_pairs = R"({
    "tribological_pairs" : [
        {"materials" : ["A", "C"], "parameters" : {"FRICTION_COEFFICIENT" : 0.1}},
        {"materials" : ["C", "B"], "parameters" : {"FRICTION_COEFFICIENT" : 0.5}}
    ]})";
} // namespace

/**
* The materials are found with the elements: solids, shells, and a quadratic face divided in two conditions. The Ids of the properties are not consecutive
*/
KRATOS_TEST_CASE_IN_SUITE(AssignTribologicalPropertiesProcessMaterials, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    auto& r_contact = r_model_part.CreateSubModelPart("Contact").CreateSubModelPart("ContactSub0");
    auto p_conditions_properties = r_model_part.CreateNewProperties(1);

    const auto create_part = [&](const std::string& rName, const IndexType Id, const std::string& rElement, const std::vector<IndexType>& rNodes) {
        auto& r_part = r_model_part.CreateSubModelPart(rName);
        r_part.CreateNewElement(rElement, Id, rNodes, r_model_part.CreateNewProperties(10 * Id));
    };
    const std::vector<std::array<double, 3>> coordinates{{0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}, {0,0,1}, {1,0,1}, {1,1,1}, {0,1,1}, {2,0,0}, {2,2,0}, {1.5,0,0}, {2,1,0}, {1.5,0.5,0}, {5,0,0}, {6,0,0}, {6,1,0}};
    for (IndexType i = 0; i < coordinates.size(); ++i) r_contact.CreateNewNode(i + 1, coordinates[i][0], coordinates[i][1], coordinates[i][2]);
    create_part("Solid", 1, "Element3D8N", {1, 2, 3, 4, 5, 6, 7, 8});
    create_part("Quadratic", 2, "Element2D6N", {2, 9, 10, 11, 12, 13});
    create_part("Shell", 3, "Element3D3N", {14, 15, 16});
    std::vector<Condition::Pointer> conditions{
        r_contact.CreateNewCondition("SurfaceCondition3D4N", 1, {{5, 6, 7, 8}}, p_conditions_properties),
        r_contact.CreateNewCondition("LineCondition2D2N", 2, {{9, 12}}, p_conditions_properties),
        r_contact.CreateNewCondition("LineCondition2D2N", 3, {{12, 10}}, p_conditions_properties),
        r_contact.CreateNewCondition("SurfaceCondition3D3N", 4, {{16, 15, 14}}, p_conditions_properties)
    };

    Parameters parameters(R"({
        "materials" : [
            {"model_part_name" : "Main.Solid", "properties_id" : 10, "Material" : {"name" : "Steel"}},
            {"model_part_name_list" : ["Main.Quadratic"], "properties_id" : 20, "Material" : {"name" : "Rubber"}},
            {"model_part_name" : "Main.Shell", "properties_id" : 30, "Material" : {"name" : "Aluminium"}}
        ],
        "surface_states" : {"Lubricated" : ["Main.Oil"]},
        "tribological_pairs" : [
            {"materials" : ["Steel", "Steel"], "parameters" : {"FRICTION_COEFFICIENT" : 0.1}},
            {"materials" : ["Rubber", "Rubber"], "parameters" : {"FRICTION_COEFFICIENT" : 0.2}},
            {"materials" : ["Aluminium", "Aluminium"], "parameters" : {"FRICTION_COEFFICIENT" : 0.3}},
            {"materials" : ["Aluminium", "Aluminium"], "surface_states" : ["", "Lubricated"], "frictional_law" : "Tresca", "parameters" : {"TRESCA_FRICTION_THRESHOLD" : 7.0}}
        ]
    })");
    auto& r_oil = r_model_part.CreateSubModelPart("Oil");
    AssignTribologicalPropertiesProcess process(r_model_part, parameters);
    process.ExecuteInitialize();

    KRATOS_EXPECT_NEAR(InitialFriction(*conditions[0]), 0.1, 1.0e-12);
    KRATOS_EXPECT_NEAR(InitialFriction(*conditions[1]), 0.2, 1.0e-12);
    KRATOS_EXPECT_NEAR(InitialFriction(*conditions[2]), 0.2, 1.0e-12);
    KRATOS_EXPECT_NEAR(InitialFriction(*conditions[3]), 0.3, 1.0e-12);
    KRATOS_EXPECT_EQ(conditions[1]->GetGeometry().GetValue(TRIBOLOGICAL_SURFACE), conditions[2]->GetGeometry().GetValue(TRIBOLOGICAL_SURFACE));
    KRATOS_EXPECT_NE(conditions[0]->GetGeometry().GetValue(TRIBOLOGICAL_SURFACE), conditions[1]->GetGeometry().GetValue(TRIBOLOGICAL_SURFACE));

    // The names are kept if the Ids change, as InterfacePreprocessCondition does
    IndexType id = 0;
    for (auto& r_properties : r_model_part.rProperties()) r_properties.SetId(++id);
    r_oil.AddNodes({14, 15, 16});
    AssignTribologicalPropertiesProcess(r_model_part, parameters).ExecuteInitialize();
    KRATOS_EXPECT_NEAR(InitialFriction(*conditions[0]), 0.1, 1.0e-12);
    KRATOS_EXPECT_NEAR(InitialFriction(*conditions[2]), 0.2, 1.0e-12);

    // The most specific pair is the one of the lubricated surface
    const auto& r_node = conditions[3]->GetGeometry()[0];
    KRATOS_EXPECT_EQ(r_node.GetValue(FRICTIONAL_LAW)->Info(), "TrescaFrictionalLaw");
    KRATOS_EXPECT_NEAR(r_node.GetValue(TRESCA_FRICTION_THRESHOLD), 7.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(r_node.GetValue(FRICTION_COEFFICIENT), 0.0, 1.0e-12);
}

/**
* The friction of a node over two materials is the average with the overlap
*/
KRATOS_TEST_CASE_IN_SUITE(AssignTribologicalPropertiesProcessOverlap, KratosContactStructuralMechanicsFastSuite)
{
    for (const auto& r_sizes : std::vector<std::array<IndexType, 2>>{{2, 2}, {3, 3}, {4, 4}, {3, 4}, {4, 3}}) {
        for (const double position : {0.0, 0.25, 0.5, 1.0}) {
            Model model;
            auto& r_model_part = CreateTwoMasters(model, r_sizes[0], r_sizes[1], position);
            AssignTribologicalPropertiesProcess process(r_model_part, Parameters(two_pairs));
            process.ExecuteInitialize();
            process.ExecuteInitializeSolutionStep();

            // The sum of mu in the surface is the exact one, 1 - position over the first material
            const double length_a = 1.0 - position;
            double left = 0.0, right = 0.0;
            IndexType number_of_nodes = 0;
            for (const auto& r_node : r_model_part.Nodes()) {
                if (r_node.Y() + r_node.Z() > 0.0005 && (r_sizes[0] == 2 ? r_node.Y() : r_node.Z()) > 0.0005) {
                    ++number_of_nodes;
                    (r_node.X() < position + 0.5 ? left : right) += r_node.GetValue(FRICTION_COEFFICIENT);
                }
            }
            left /= 0.5 * number_of_nodes;
            right /= 0.5 * number_of_nodes;
            KRATOS_EXPECT_EQ(number_of_nodes, r_sizes[0] == 2 ? 2 : 4);
            if (r_sizes[0] != 3) { // With triangles the two nodes of a side have different weights
                // The integral of each linear shape function over the first material, divided by the total one (0.5)
                const double weight_left = 2.0 * (length_a - 0.5 * length_a * length_a);
                const double weight_right = length_a * length_a;
                const double tolerance = r_sizes[0] == 2 ? 1.0e-6 : 1.0e-3; // The shape functions of the quadrilaterals are not linear, and they are integrated with the centers of the triangles
                KRATOS_EXPECT_NEAR(left, 0.1 * weight_left + 0.5 * (1.0 - weight_left), tolerance);
                KRATOS_EXPECT_NEAR(right, 0.1 * weight_right + 0.5 * (1.0 - weight_right), tolerance);
            } else if (position == 0.0 || position == 1.0) {
                KRATOS_EXPECT_NEAR(left, position == 0.0 ? 0.1 : 0.5, 1.0e-6);
                KRATOS_EXPECT_NEAR(right, position == 0.0 ? 0.1 : 0.5, 1.0e-6);
            } else {
                KRATOS_EXPECT_GT(right, left);
            }
        }
    }
}

/**
* If the laws are different, the one with the biggest overlap is considered
*/
KRATOS_TEST_CASE_IN_SUITE(AssignTribologicalPropertiesProcessDifferentLaws, KratosContactStructuralMechanicsFastSuite)
{
    for (const double position : {0.1, 0.9}) {
        Model model;
        auto& r_model_part = CreateTwoMasters(model, 2, 2, position);
        AssignTribologicalPropertiesProcess process(r_model_part, Parameters(R"({
            "tribological_pairs" : [{"materials" : ["A", "C"], "parameters" : {"FRICTION_COEFFICIENT" : 0.1}}],
            "default_pair" : {"frictional_law" : "TrescaFrictionalLaw", "parameters" : {"TRESCA_FRICTION_THRESHOLD" : 5.0}}
        })"));
        process.ExecuteInitialize();
        process.Execute();
        for (const auto& r_node : r_model_part.Nodes()) {
            if (r_node.Y() > 0.0005) {
                const bool is_coulomb = position < 0.5;
                KRATOS_EXPECT_EQ(r_node.GetValue(FRICTIONAL_LAW)->Info(), is_coulomb ? "CoulombFrictionalLaw" : "TrescaFrictionalLaw");
                KRATOS_EXPECT_NEAR(r_node.GetValue(FRICTION_COEFFICIENT), is_coulomb ? 0.1 : 0.0, 1.0e-12);
                KRATOS_EXPECT_NEAR(r_node.GetValue(TRESCA_FRICTION_THRESHOLD), is_coulomb ? 0.0 : 5.0, 1.0e-12);
            }
        }
    }
}

/**
* The errors in the definition
*/
KRATOS_TEST_CASE_IN_SUITE(AssignTribologicalPropertiesProcessErrors, KratosContactStructuralMechanicsFastSuite)
{
    Model model;
    auto& r_model_part = CreateTwoMasters(model, 2, 2, 0.5);
    const auto run = [&r_model_part](const std::string& rPairs) {
        AssignTribologicalPropertiesProcess process(r_model_part, Parameters("{\"tribological_pairs\" : [" + rPairs + "]}"));
        process.ExecuteInitialize();
        process.Execute();
    };
    const std::string first_pair = R"({"materials" : ["A", "C"], "parameters" : {"FRICTION_COEFFICIENT" : 0.1}})";

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(""), "There are not any tribological pairs defined");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(first_pair), "There is no tribological pair, nor a default one, for \"C\" and \"B\"");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(first_pair + "," + R"({"materials" : ["C", "A"]})"), "There are several tribological pairs, equally specific, for");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(R"({"materials" : ["A"]})"), "A tribological pair needs two \"materials\"");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(R"({"materials" : ["A", "C"], "surface_states" : ["Wet", ""]})"), "The surface state \"Wet\" is not defined");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(R"({"materials" : ["A", "C"], "frictional_law" : "Coulom"})"), "The frictional law \"Coulom\" is not registered");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(R"({"materials" : ["A", "C"], "parameters" : {"FRICTION_COHESION" : 1.0}})"), "\"FRICTION_COHESION\" is not a parameter of CoulombFrictionalLaw");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(run(R"({"materials" : ["A", "C"], "parameters" : {"FRICTION_COEFFICIENT" : -0.1}})"), "FRICTION_COEFFICIENT is negative");
}

/**
* The factors of a value
*/
KRATOS_TEST_CASE_IN_SUITE(TribologicalValueEvaluate, KratosContactStructuralMechanicsFastSuite)
{
    using Surface = TribologicalValue::Surface;
    using Location = TribologicalValue::Location;
    Node slave(1, 1.0, 2.0, 0.0), master_1(2, 3.0, 0.0, 0.0), master_2(3, 5.0, 0.0, 0.0);
    slave.X() = 1.5;
    slave.SetValue(TEMPERATURE, 120.0);
    master_1.SetValue(TEMPERATURE, 20.0);
    master_2.SetValue(TEMPERATURE, 220.0);
    const Surface steel{"Steel", ""}, oiled_steel{"Steel", "Oil"}, rubber{"Rubber", ""};
    const Location slave_location{&steel, {{&slave, 1.0}}}, master_location{&rubber, {{&master_1, 0.25}, {&master_2, 0.75}}}, unknown_location;
    const auto evaluate = [&](const std::string& rSettings) {
        const Parameters parameters("{\"value\" : " + rSettings + "}");
        const TribologicalValue value(parameters["value"]);
        return TribologicalValue(value).Evaluate(slave_location, master_location, 0.5); // The copy must be the same
    };

    KRATOS_EXPECT_NEAR(evaluate("0.3"), 0.3, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate("2"), 2.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate("\"t + 10.0*x + 100.0*X + 1000.0*y\""), 0.5 + 15.0 + 100.0 + 2000.0, 1.0e-9);
    KRATOS_EXPECT_NEAR(evaluate(R"({"function" : "X", "attached_to" : "Steel"})"), 1.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate(R"({"function" : "X", "attached_to" : "Rubber"})"), 4.5, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate(R"({"variable" : "TEMPERATURE"})"), 120.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate(R"({"variable" : "TEMPERATURE", "attached_to" : "Rubber"})"), 170.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate(R"({"variable" : "TEMPERATURE", "data" : [[20, 1.0], [220, 0.5]]})"), 0.75, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate(R"({"variable" : "TEMPERATURE", "data" : [[150, 1.0], [220, 0.5]]})"), 1.0, 1.0e-12); // Constant out of the table
    KRATOS_EXPECT_NEAR(evaluate(R"({"variable" : "TEMPERATURE", "data" : [[10, 1.0], [20, 0.5]]})"), 0.5, 1.0e-12);
    KRATOS_EXPECT_NEAR(evaluate(R"({"variable" : "ACCUMULATED_SLIP", "data" : [[0, 1.0], [1, 0.5]]})"), 1.0, 1.0e-12); // It has not slid yet
    KRATOS_EXPECT_NEAR(evaluate(R"({"value" : 0.2, "factors" : ["2.0*t + 1.0", 0.5, {"factors" : [3.0, "X"]}]})"), 0.2 * 2.0 * 0.5 * 3.0, 1.0e-12);

    // If the node is not paired yet, the factors which are not known are ignored
    const Parameters attached(R"({"factors" : [2.0, {"function" : "X", "attached_to" : "Rubber"}]})");
    KRATOS_EXPECT_NEAR(TribologicalValue(attached).Evaluate(slave_location, unknown_location, 0.0), 2.0, 1.0e-12);
    KRATOS_EXPECT_TRUE(TribologicalValue(attached).IsAttached());
    const Parameters missing(R"({"value" : 2.0, "factors" : [{"variable" : "PRESSURE"}]})");
    KRATOS_EXPECT_NEAR(TribologicalValue(missing).Evaluate(slave_location, unknown_location, 0.0), 2.0, 1.0e-12);

    // The state is valid too, and it is necessary if the material is the same one
    const Parameters attached_oil(R"({"function" : "X", "attached_to" : "Oil"})"), attached_steel(R"({"function" : "X", "attached_to" : "Steel"})");
    const Location oiled_master{&oiled_steel, {{&master_1, 1.0}}};
    KRATOS_EXPECT_NEAR(TribologicalValue(attached_oil).Evaluate(slave_location, oiled_master, 0.0), 3.0, 1.0e-12);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(TribologicalValue(attached_steel).Evaluate(slave_location, oiled_master, 0.0), "must be the material or the state of one, and only one, of the surfaces");

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate(R"({"function" : "X", "attached_to" : "Stel"})"), "must be the material or the state of one, and only one, of the surfaces");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate(R"({"variable" : "PRESSURE"})"), "The friction depends on PRESSURE, which is not defined in the node 1");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate(R"({"variable" : "TEMPERATUR"})"), "\"TEMPERATUR\" is not a variable with a scalar value");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate(R"({"variable" : "TEMPERATURE", "data" : [[2, 1.0], [1, 1.0]]})"), "The arguments of a table must be increasing");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate(R"({"variable" : "WEAR_DEPTH", "attached_to" : "Steel"})"), "is stored in the slave nodes");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate(R"({"function" : "X", "atached_to" : "Steel"})"), "\"atached_to\" is not valid");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(evaluate("true"), "A tribological parameter must be a number, a function, or an object");
}

/**
* A pattern attached to the master moves with it, and the evaluation is correct with any number of threads
*/
KRATOS_TEST_CASE_IN_SUITE(AssignTribologicalPropertiesProcessMovingMaster, KratosContactStructuralMechanicsFastSuite)
{
    const IndexType number_of_faces = 200;
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    auto& r_sub_model_part = r_model_part.CreateSubModelPart("Contact").CreateSubModelPart("ContactSub0");
    auto& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");
    auto p_properties_a = r_model_part.CreateNewProperties(1), p_properties_b = r_model_part.CreateNewProperties(2);
    p_properties_a->SetValue(IDENTIFIER, std::string("A"));
    p_properties_b->SetValue(IDENTIFIER, std::string("B"));
    for (IndexType i = 0; i <= number_of_faces; ++i) {
        r_sub_model_part.CreateNewNode(i + 1, i, 0.0, 0.0);
        r_sub_model_part.CreateNewNode(number_of_faces + i + 2, i, 0.001, 0.0);
    }
    std::vector<Condition::Pointer> masters, slaves;
    for (IndexType i = 0; i < number_of_faces; ++i) {
        masters.push_back(r_sub_model_part.CreateNewCondition("LineCondition2D2N", 2 * i + 1, {{i + 2, i + 1}}, p_properties_a));
        slaves.push_back(r_sub_model_part.CreateNewCondition("LineCondition2D2N", 2 * i + 2, {{number_of_faces + i + 2, number_of_faces + i + 3}}, p_properties_b));
    }

    // The master moves 1.25, so the slave i is over the masters i - 2 and i - 1
    for (IndexType i = 0; i <= number_of_faces; ++i) r_model_part.GetNode(i + 1).X() += 1.25;
    for (IndexType i = 2; i < number_of_faces; ++i) {
        for (IndexType j = i - 2; j < i; ++j) r_computing_model_part.AddCondition(Kratos::make_intrusive<PairedCondition>(2 * number_of_faces + 2 * i + j - i + 3, slaves[i]->pGetGeometry(), p_properties_b, masters[j]->pGetGeometry()));
    }
    r_model_part.GetProcessInfo()[TIME] = 2.0;

    const int number_of_threads = ParallelUtilities::GetNumThreads();
    for (const int threads : {1, 4}) {
        ParallelUtilities::SetNumThreads(threads);
        const std::vector<std::pair<std::string, double>> values{{R"({"function" : "t*X", "attached_to" : "A"})", -1.25}, {R"({"function" : "t*x", "attached_to" : "A"})", 0.0}, {R"("t*X")", 0.0}};
        for (const auto& r_value : values) {
            AssignTribologicalPropertiesProcess process(r_model_part, Parameters(R"({"tribological_pairs" : [{"materials" : ["A", "B"], "parameters" : {"FRICTION_COEFFICIENT" : )" + r_value.first + "}}]}"));
            process.ExecuteInitialize();
            process.Execute();
            for (IndexType i = 2; i <= number_of_faces; ++i) {
                KRATOS_EXPECT_NEAR(r_model_part.GetNode(number_of_faces + i + 2).GetValue(FRICTION_COEFFICIENT), 2.0 * (i + r_value.second), 1.0e-9);
            }
        }
    }
    ParallelUtilities::SetNumThreads(number_of_threads);

    // The values which are not valid are detected when they are evaluated
    AssignTribologicalPropertiesProcess process(r_model_part, Parameters(R"({"tribological_pairs" : [{"materials" : ["A", "B"], "parameters" : {"FRICTION_COEFFICIENT" : "1.0 - t"}}]})"));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(process.ExecuteInitialize(), "FRICTION_COEFFICIENT is negative");
}

}  // namespace Kratos::Testing.
