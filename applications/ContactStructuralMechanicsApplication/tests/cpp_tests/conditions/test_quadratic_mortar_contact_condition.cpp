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
#include <cmath>
#include <map>
#include <random>

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/triangle_3d_6.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/quadrilateral_3d_8.h"
#include "geometries/quadrilateral_3d_9.h"
#include "processes/find_global_nodal_entity_neighbours_process.h"
#include "utilities/normal_calculation_utils.h"

// Application includes
#include "custom_conditions/ALM_frictionless_mortar_contact_condition.h"
#include "custom_conditions/ALM_frictionless_components_mortar_contact_condition.h"
#include "custom_conditions/ALM_frictional_mortar_contact_condition.h"
#include "custom_conditions/penalty_frictionless_mortar_contact_condition.h"
#include "custom_conditions/quadratic_mortar_contact_condition.h"
#include "custom_utilities/active_set_utilities.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{

namespace
{

/// The generated condition of each formulation, with the derivatives of the normals
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
struct GeneratedCondition;

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
struct GeneratedCondition<TDim, TNumNodes, TNumNodesMaster, FrictionalCase::FRICTIONLESS>
{
    using Type = AugmentedLagrangianMethodFrictionlessMortarContactCondition<TDim, TNumNodes, true, TNumNodesMaster>;
};

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
struct GeneratedCondition<TDim, TNumNodes, TNumNodesMaster, FrictionalCase::FRICTIONLESS_COMPONENTS>
{
    using Type = AugmentedLagrangianMethodFrictionlessComponentsMortarContactCondition<TDim, TNumNodes, true, TNumNodesMaster>;
};

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
struct GeneratedCondition<TDim, TNumNodes, TNumNodesMaster, FrictionalCase::FRICTIONLESS_PENALTY>
{
    using Type = PenaltyMethodFrictionlessMortarContactCondition<TDim, TNumNodes, true, TNumNodesMaster>;
};

template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster>
struct GeneratedCondition<TDim, TNumNodes, TNumNodesMaster, FrictionalCase::FRICTIONAL>
{
    using Type = AugmentedLagrangianMethodFrictionalMortarContactCondition<TDim, TNumNodes, true, TNumNodesMaster>;
};

/// Gives access to the local systems of the generated code
template<class TCondition>
class ExposedCondition : public TCondition
{
public:
    using TCondition::TCondition;
    using TCondition::CalculateLocalLHS;
    using TCondition::CalculateLocalRHS;

    auto& GetPreviousMortarOperators() requires requires { this->mPreviousMortarOperators; }
    {
        return this->mPreviousMortarOperators;
    }
};

/// The geometry of a facet
Geometry<Node>::Pointer CreateFacet(const PointerVector<Node>& rNodes, const std::size_t Dimension)
{
    if (Dimension == 2) {
        if (rNodes.size() == 2) return Kratos::make_shared<Line2D2<Node>>(rNodes);
        return Kratos::make_shared<Line2D3<Node>>(rNodes);
    }
    switch (rNodes.size()) {
        case 3: return Kratos::make_shared<Triangle3D3<Node>>(rNodes);
        case 4: return Kratos::make_shared<Quadrilateral3D4<Node>>(rNodes);
        case 6: return Kratos::make_shared<Triangle3D6<Node>>(rNodes);
        case 8: return Kratos::make_shared<Quadrilateral3D8<Node>>(rNodes);
        default: return Kratos::make_shared<Quadrilateral3D9<Node>>(rNodes);
    }
}

/// Adds the variables which the conditions need
ModelPart& CreateContactModelPart(Model& rModel, const std::size_t Dimension)
{
    ModelPart& r_model_part = rModel.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
    r_model_part.AddNodalSolutionStepVariable(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    r_model_part.CreateNewProperties(0);
    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[DOMAIN_SIZE] = Dimension;
    r_process_info[STEP] = 1;
    r_process_info[SCALE_FACTOR] = 1.7;
    return r_model_part;
}

/// The random state of a slave node
void SetNodalState(Node& rNode, const bool IsActive, std::mt19937& rGenerator)
{
    std::uniform_real_distribution<double> random(-1.0, 1.0);
    rNode.SetValue(INITIAL_PENALTY, 3.0 + random(rGenerator));
    rNode.SetValue(DYNAMIC_FACTOR, 1.0 + 0.3 * random(rGenerator));
    rNode.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = random(rGenerator);
    for (std::size_t i = 0; i < 3; ++i) rNode.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)[i] = random(rGenerator);
    rNode.Set(ACTIVE, IsActive);

    // Friction
    array_1d<double, 3> tangent;
    for (std::size_t i = 0; i < 3; ++i) tangent[i] = random(rGenerator);
    rNode.SetValue(TANGENT_XI, tangent);
    rNode.SetValue(FRICTION_COEFFICIENT, 0.3 + 0.2 * random(rGenerator));
}

/// The loops must give the same as the generated code, for any operators
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void CheckKernels()
{
    using KernelsType = MortarContactKernels<TDim, TNumNodes, TNumNodesMaster, TFormulation>;
    using ConditionType = ExposedCondition<typename GeneratedCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>::Type>;

    std::mt19937 generator(7);
    std::uniform_real_distribution<double> random(-1.0, 1.0);
    const auto fill = [&](auto& rMatrix) {
        for (std::size_t i = 0; i < rMatrix.size1(); ++i) for (std::size_t j = 0; j < rMatrix.size2(); ++j) rMatrix(i, j) = random(generator);
    };

    Model model;
    ModelPart& r_model_part = CreateContactModelPart(model, TDim);
    PointerVector<Node> slave_nodes, master_nodes;
    for (std::size_t i = 0; i < TNumNodes + TNumNodesMaster; ++i) {
        (i < TNumNodes ? slave_nodes : master_nodes).push_back(r_model_part.CreateNewNode(i + 1, random(generator), random(generator), TDim == 2 ? 0.0 : random(generator)));
    }
    ConditionType condition(1, CreateFacet(slave_nodes, TDim), r_model_part.pGetProperties(0), CreateFacet(master_nodes, TDim));

    typename ConditionType::MortarConditionMatrices operators;
    typename ConditionType::DerivativeDataType derivative_data;
    const std::size_t number_operator_derivatives = operators.DeltaDOperator.size();

    // All the combinations of states. The slip is computed with both definitions
    constexpr bool is_frictional = TFormulation == FrictionalCase::FRICTIONAL;
    for (std::size_t i_case = 0; i_case < (is_frictional ? (2u << (2 * TNumNodes)) : (1u << TNumNodes)); ++i_case) {
        const std::size_t active_set = i_case & ((1u << TNumNodes) - 1);
        const std::size_t slip_set = (i_case >> TNumNodes) & ((1u << TNumNodes) - 1);
        const bool is_objective = i_case >> (2 * TNumNodes);
        for (std::size_t i = 0; i < TNumNodes; ++i) {
            SetNodalState(slave_nodes[i], active_set & (1u << i), generator);
            slave_nodes[i].Set(SLIP, slip_set & (1u << i));
        }

        typename KernelsType::NodalData data;
        struct KernelOperators : public KernelsType::OperatorDerivatives
        {
            typename KernelsType::SlaveMatrixType D, GapD;
            typename KernelsType::MasterMatrixType M;
        } kernel_operators;
        kernel_operators.DeltaD.resize(KernelsType::NumDofs, ZeroMatrix(TNumNodes, TNumNodes));
        kernel_operators.DeltaM.resize(KernelsType::NumDofs, ZeroMatrix(TNumNodes, TNumNodesMaster));
        std::vector<typename KernelsType::SlaveNodalType> delta_normals(KernelsType::NumSlaveDofs);
        fill(data.SlaveCoordinates);
        fill(data.MasterCoordinates);
        fill(data.Normals);
        for (std::size_t i = 0; i < TNumNodes; ++i) row(data.Normals, i) /= norm_2(row(data.Normals, i));
        fill(kernel_operators.D);
        fill(kernel_operators.M);
        for (std::size_t i = 0; i < number_operator_derivatives; ++i) {
            fill(kernel_operators.DeltaD[i]);
            fill(kernel_operators.DeltaM[i]);
        }
        // The generated code has the same operators in the gap and in the forces
        noalias(kernel_operators.GapD) = kernel_operators.D;
        kernel_operators.DeltaGapD = kernel_operators.DeltaD;
        for (auto& r_delta_normal : delta_normals) { // The derivative of a unit vector is orthogonal to it
            fill(r_delta_normal);
            for (std::size_t i = 0; i < TNumNodes; ++i) {
                const double projection = inner_prod(row(r_delta_normal, i), row(data.Normals, i));
                row(r_delta_normal, i) -= projection * row(data.Normals, i);
            }
        }

        data.ScaleFactor = 1.7;
        for (std::size_t i = 0; i < TNumNodes; ++i) {
            const Node& r_node = slave_nodes[i];
            data.PenaltyParameter[i] = r_node.GetValue(INITIAL_PENALTY);
            data.DynamicFactor[i] = r_node.GetValue(DYNAMIC_FACTOR);
            data.IsActive[i] = r_node.Is(ACTIVE);
            if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
                data.Multipliers(i, 0) = r_node.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
            } else if constexpr (TFormulation != FrictionalCase::FRICTIONLESS_PENALTY) {
                for (std::size_t j = 0; j < TDim; ++j) data.Multipliers(i, j) = r_node.FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER)[j];
            }
        }

        // The same data for the generated code
        noalias(derivative_data.NormalSlave) = data.Normals;
        noalias(derivative_data.X1) = 0.5 * data.SlaveCoordinates;
        noalias(derivative_data.u1) = 0.5 * data.SlaveCoordinates;
        noalias(derivative_data.X2) = 0.5 * data.MasterCoordinates;
        noalias(derivative_data.u2) = 0.5 * data.MasterCoordinates;
        noalias(derivative_data.PenaltyParameter) = data.PenaltyParameter;
        derivative_data.ScaleFactor = data.ScaleFactor;
        for (std::size_t i = 0; i < delta_normals.size(); ++i) noalias(derivative_data.DeltaNormalSlave[i]) = delta_normals[i];
        noalias(operators.DOperator) = kernel_operators.D;
        noalias(operators.MOperator) = kernel_operators.M;
        for (std::size_t i = 0; i < number_operator_derivatives; ++i) {
            noalias(operators.DeltaDOperator[i]) = kernel_operators.DeltaD[i];
            noalias(operators.DeltaMOperator[i]) = kernel_operators.DeltaM[i];
        }

        if constexpr (is_frictional) {
            data.TangentFactor = 0.13;
            data.IsObjectiveSlip = is_objective;
            fill(data.PreviousSlaveCoordinates);
            fill(data.PreviousMasterCoordinates);
            fill(data.PreviousD);
            fill(data.PreviousM);
            noalias(data.Tangents) = MortarUtilities::ComputeTangentMatrix<TNumNodes, TDim>(condition.GetParentGeometry());
            for (std::size_t i = 0; i < TNumNodes; ++i) {
                data.FrictionCoefficient[i] = slave_nodes[i].GetValue(FRICTION_COEFFICIENT);
                data.IsSlip[i] = slave_nodes[i].Is(SLIP);
            }

            r_model_part.GetProcessInfo()[OPERATOR_THRESHOLD] = is_objective ? 0.0 : 1.0e10;
            derivative_data.TangentFactor = data.TangentFactor;
            noalias(derivative_data.u1old) = data.PreviousSlaveCoordinates - derivative_data.X1;
            noalias(derivative_data.u2old) = data.PreviousMasterCoordinates - derivative_data.X2;
            noalias(condition.GetPreviousMortarOperators().DOperator) = data.PreviousD;
            noalias(condition.GetPreviousMortarOperators().MOperator) = data.PreviousM;
        }

        Matrix lhs, reference_lhs(KernelsType::MatrixSize, KernelsType::MatrixSize);
        Vector rhs, reference_rhs(KernelsType::MatrixSize);
        KernelsType::CalculateLHS(data, kernel_operators, delta_normals, {}, lhs);
        KernelsType::CalculateRHS(data, kernel_operators, rhs);
        condition.CalculateLocalLHS(reference_lhs, operators, derivative_data, active_set, r_model_part.GetProcessInfo());
        condition.CalculateLocalRHS(reference_rhs, operators, derivative_data, active_set, r_model_part.GetProcessInfo());

        KRATOS_EXPECT_VECTOR_NEAR(rhs, reference_rhs, 1.0e-12 * (1.0 + norm_inf(reference_rhs)));
        KRATOS_EXPECT_MATRIX_NEAR(lhs, reference_lhs, 1.0e-12 * (1.0 + norm_inf(reference_lhs)));
    }
}

/**
 * @brief Creates a curved surface with several facets
 * @param Size The number of nodes of each facet
 * @param Divisions The number of divisions on each direction
 * @param Reverse If the normal points downwards
 * @param rFunction Gives the position of each point
 * @return The facets
 */
template<class TFunction>
std::vector<Geometry<Node>::Pointer> CreateSurface(
    ModelPart& rModelPart,
    const std::size_t Dimension,
    const std::size_t Size,
    const std::array<int, 2>& rDivisions,
    const bool Reverse,
    const TFunction& rFunction
    )
{
    std::map<std::array<int, 2>, Node::Pointer> nodes;
    std::vector<Geometry<Node>::Pointer> facets;

    // The nodes are on a grid of half facets
    const auto add_facet = [&](const std::vector<std::array<int, 2>>& rPoints) {
        PointerVector<Node> facet_nodes;
        for (std::size_t i = 0; i < Size; ++i) {
            const auto& r_point = rPoints[i];
            if (nodes.find(r_point) == nodes.end()) {
                const array_1d<double, 3> x = rFunction(0.5 * r_point[0] / rDivisions[0], Dimension == 2 ? 0.0 : 0.5 * r_point[1] / rDivisions[1]);
                nodes[r_point] = rModelPart.CreateNewNode(rModelPart.GetRootModelPart().NumberOfNodes() + 1, x[0], x[1], x[2]);
            }
            facet_nodes.push_back(nodes[r_point]);
        }
        facets.push_back(CreateFacet(facet_nodes, Dimension));
    };

    if (Dimension == 2) { // The normal of the lines points to the right of their direction
        for (int i = 0; i < rDivisions[0]; ++i) {
            if (Reverse) {
                add_facet({{2*i, 0}, {2*i + 2, 0}, {2*i + 1, 0}});
            } else {
                add_facet({{2*i + 2, 0}, {2*i, 0}, {2*i + 1, 0}});
            }
        }
        return facets;
    }

    for (int i = 0; i < rDivisions[0]; ++i) {
        for (int j = 0; j < rDivisions[1]; ++j) {
            const std::array<int, 2> a = {2*i, 2*j}, b = {2*i + 2, 2*j}, c = {2*i + 2, 2*j + 2}, d = {2*i, 2*j + 2};
            const auto mid = [](const std::array<int, 2>& rA, const std::array<int, 2>& rB) -> std::array<int, 2> {return {(rA[0] + rB[0])/2, (rA[1] + rB[1])/2};};
            if (Size == 3 || Size == 6) {
                if (Reverse) {
                    add_facet({a, c, b, mid(a, c), mid(c, b), mid(b, a)});
                    add_facet({a, d, c, mid(a, d), mid(d, c), mid(c, a)});
                } else {
                    add_facet({a, b, c, mid(a, b), mid(b, c), mid(c, a)});
                    add_facet({a, c, d, mid(a, c), mid(c, d), mid(d, a)});
                }
            } else if (Reverse) {
                add_facet({a, d, c, b, mid(a, d), mid(d, c), mid(c, b), mid(b, a), mid(a, c)});
            } else {
                add_facet({a, b, c, d, mid(a, b), mid(b, c), mid(c, d), mid(d, a), mid(a, c)});
            }
        }
    }
    return facets;
}

/// The LHS must be the derivative of the RHS, including the one of the averaged normals, on curved and partially covered facets
template<std::size_t TDim, std::size_t TNumNodes, std::size_t TNumNodesMaster, FrictionalCase TFormulation>
void CheckTangent(const bool ObjectiveSlip = true)
{
    using ConditionType = QuadraticMortarContactCondition<TDim, TNumNodes, TNumNodesMaster, TFormulation>;

    Model model;
    ModelPart& r_model_part = CreateContactModelPart(model, TDim);
    ModelPart& r_slave_model_part = r_model_part.CreateSubModelPart("Slave");
    ModelPart& r_master_model_part = r_model_part.CreateSubModelPart("Master");
    ModelPart& r_computing_model_part = r_model_part.CreateSubModelPart("ComputingContact");
    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[CONSIDER_NORMAL_VARIATION] = static_cast<int>(NormalDerivativesComputation::NODAL_ELEMENTAL_DERIVATIVES);

    // The slave points upwards. The curvature is different on both sides
    const auto position = [](const double X, const double Y, const double Curvature, const double Height) -> array_1d<double, 3> {
        array_1d<double, 3> x;
        const double height = Height + Curvature * (X * X + 0.3 * X + (TDim == 3 ? 0.7 * Y * Y + 0.4 * X * Y : 0.0));
        x[0] = X;
        x[1] = TDim == 3 ? Y : height;
        x[2] = TDim == 3 ? height : 0.0;
        return x;
    };
    const auto slave_facets = CreateSurface(r_slave_model_part, TDim, TNumNodes, {3, 2}, false, [&](const double X, const double Y) {return position(X, Y, 0.15, 0.0);});
    const auto master_facets = CreateSurface(r_master_model_part, TDim, TNumNodesMaster, {2, 2}, true, [&](const double X, const double Y) {return position(0.07 + 0.83*X + 0.05*Y, 0.06 + 0.87*Y - 0.04*X, 0.12, 0.013);});

    std::size_t id = 0;
    for (const auto& p_facet : slave_facets) r_slave_model_part.AddCondition(Kratos::make_intrusive<Condition>(++id, p_facet, r_model_part.pGetProperties(0)));

    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
        r_node.AddDof(DISPLACEMENT_Z);
        r_node.AddDof(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
        r_node.AddDof(VECTOR_LAGRANGE_MULTIPLIER_X);
        r_node.AddDof(VECTOR_LAGRANGE_MULTIPLIER_Y);
        r_node.AddDof(VECTOR_LAGRANGE_MULTIPLIER_Z);
    }
    std::mt19937 generator(3);
    for (auto& r_node : r_slave_model_part.Nodes()) SetNodalState(r_node, r_node.Id() % 5 != 0, generator);

    const auto update_normals = [&]() {
        NormalCalculationUtils().CalculateUnitNormals<ModelPart::ConditionsContainerType>(r_slave_model_part, true);
    };
    FindGlobalNodalEntityNeighboursProcess<ModelPart::ConditionsContainerType>(r_slave_model_part).Execute();

    // With friction the previous step is another configuration, and there are nodes with slip and without it
    constexpr bool is_frictional = TFormulation == FrictionalCase::FRICTIONAL;
    r_process_info[TANGENT_FACTOR] = 0.13;
    r_process_info[OPERATOR_THRESHOLD] = ObjectiveSlip ? 0.0 : 1.0e10;
    std::uniform_real_distribution<double> random(-1.0, 1.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(SLIP, r_node.Id() % 2 == 0);
        for (std::size_t i = 0; i < TDim; ++i) r_node.FastGetSolutionStepValue(DISPLACEMENT, 1)[i] = 0.01 * random(generator);
    }
    const auto move_to_previous = [&](const double Factor) {
        for (auto& r_node : r_model_part.Nodes()) noalias(r_node.Coordinates()) += Factor * r_node.FastGetSolutionStepValue(DISPLACEMENT, 1);
        update_normals();
    };

    const auto reset_weighted_values = [&]() {
        for (auto& r_node : r_slave_model_part.Nodes()) {
            r_node.FastGetSolutionStepValue(WEIGHTED_GAP) = 0.0;
            r_node.FastGetSolutionStepValue(WEIGHTED_SLIP) = ZeroVector(3);
        }
    };
    const auto increment = [&](Dof<double>& rDof, const double Increment) {
        Node& r_node = r_model_part.GetNode(rDof.Id());
        rDof.GetSolutionStepValue() += Increment;
        if (rDof.GetVariable() == DISPLACEMENT_X) r_node.X() += Increment;
        if (rDof.GetVariable() == DISPLACEMENT_Y) r_node.Y() += Increment;
        if (rDof.GetVariable() == DISPLACEMENT_Z) r_node.Z() += Increment;
    };
    const double step = 1.0e-7;

    // The facet in the middle of the slave has neighbours on several sides
    std::size_t number_pairs = 0;
    const auto& p_slave_facet = slave_facets[slave_facets.size() / 2];
    for (const auto& p_master_facet : master_facets) {
        auto p_condition = Kratos::make_intrusive<ConditionType>(++id, p_slave_facet, r_model_part.pGetProperties(0), p_master_facet);
        r_computing_model_part.AddCondition(p_condition);
        ConditionType& condition = *p_condition;
        condition.Initialize(r_process_info);
        move_to_previous(1.0);
        condition.InitializeSolutionStep(r_process_info);
        move_to_previous(-1.0);
        KRATOS_EXPECT_EQ(condition.Check(r_process_info), 0);

        // The weighted gap, and the slip, are the residual of the multiplier
        reset_weighted_values();
        condition.AddExplicitContribution(r_process_info);

        Matrix lhs, only_lhs;
        Vector rhs, only_rhs;
        condition.CalculateLocalSystem(lhs, rhs, r_process_info);
        if (condition.Is(ISOLATED)) continue;
        ++number_pairs;

        Condition::DofsVectorType dofs;
        condition.GetDofList(dofs, r_process_info);
        KRATOS_EXPECT_EQ(dofs.size(), rhs.size());
        KRATOS_EXPECT_EQ(dofs.size(), lhs.size1());
        KRATOS_EXPECT_EQ(dofs.size(), lhs.size2());

        condition.CalculateLeftHandSide(only_lhs, r_process_info);
        condition.CalculateRightHandSide(only_rhs, r_process_info);
        KRATOS_EXPECT_MATRIX_NEAR(lhs, only_lhs, 1.0e-14 * norm_inf(lhs));
        KRATOS_EXPECT_VECTOR_NEAR(rhs, only_rhs, 1.0e-14 * norm_inf(rhs));

        // The forces are in equilibrium
        array_1d<double, 3> total_force = ZeroVector(3);
        for (std::size_t i = 0; i < TDim * (TNumNodes + TNumNodesMaster); ++i) total_force[i % TDim] += rhs[i];
        KRATOS_EXPECT_LT(norm_2(total_force), 1.0e-12 * norm_inf(rhs));

        // The linear geometries do not have basis transformation, so each multiplier only acts on its node of the slave
        if constexpr (TFormulation != FrictionalCase::FRICTIONAL_PENALTY && TNumNodes <= 4 && !(TDim == 2 && TNumNodes == 3)) {
            for (std::size_t i = 0; i < TDim * TNumNodes; ++i) {
                for (std::size_t j = 0; j < TDim * TNumNodes; ++j) {
                    if (i / TDim != j / TDim) KRATOS_EXPECT_NEAR(lhs(TDim * TNumNodesMaster + i, TDim * (TNumNodesMaster + TNumNodes) + j), 0.0, 1.0e-12 * norm_inf(lhs));
                }
            }
        }

        if constexpr (TFormulation == FrictionalCase::FRICTIONLESS) {
            for (std::size_t i = 0; i < TNumNodes; ++i) {
                const Node& r_node = (*p_slave_facet)[i];
                if (r_node.Is(ACTIVE)) {
                    KRATOS_EXPECT_NEAR(rhs[TDim * (TNumNodes + TNumNodesMaster) + i], 1.7 * r_node.FastGetSolutionStepValue(WEIGHTED_GAP), 1.0e-14);
                }
            }
        }

        if constexpr (is_frictional) {
            for (std::size_t i = 0; i < TNumNodes; ++i) {
                const Node& r_node = (*p_slave_facet)[i];
                if (r_node.IsNot(ACTIVE) || r_node.Is(SLIP)) continue;
                KRATOS_EXPECT_GT(norm_2(r_node.FastGetSolutionStepValue(WEIGHTED_SLIP)), 1.0e-8);
                const array_1d<double, 3> expected = 1.7 * (r_node.FastGetSolutionStepValue(WEIGHTED_GAP) * r_node.FastGetSolutionStepValue(NORMAL) + r_node.FastGetSolutionStepValue(WEIGHTED_SLIP));
                for (std::size_t j = 0; j < TDim; ++j) {
                    KRATOS_EXPECT_NEAR(rhs[TDim * (TNumNodes + TNumNodesMaster + i) + j], expected[j], 1.0e-14);
                }
            }
        }

        // Central differences
        Matrix difference(dofs.size(), dofs.size());
        Vector plus, minus;
        for (std::size_t i = 0; i < dofs.size(); ++i) {
            const auto evaluate = [&](const double Increment, Vector& rResult) {
                increment(*dofs[i], Increment);
                if (rResult.size() > 0) return;
                update_normals();
                condition.CalculateRightHandSide(rResult, r_process_info);
            };
            plus.resize(0, false);
            minus.resize(0, false);
            evaluate(step, plus);
            evaluate(-2.0 * step, minus);
            evaluate(step, plus);
            column(difference, i) = (minus - plus) / (2.0 * step);
        }
        KRATOS_EXPECT_LT(norm_frobenius(lhs - difference), 1.0e-6 * norm_frobenius(lhs));
    }
    KRATOS_EXPECT_GT(number_pairs, 1);

    // The direction of the friction depends on the slip of all the pairs of each node, so the system is the one of all of them
    if constexpr (is_frictional) {
        for (auto& r_node : r_slave_model_part.Nodes()) {
            r_node.Set(SLAVE, true);
            r_node.SetValue(NODAL_AREA, 0.02 + 0.01 * random(generator));
        }

        std::map<const Dof<double>*, std::size_t> equations;
        std::vector<Dof<double>*> dofs;
        Condition::DofsVectorType condition_dofs;
        for (auto& r_condition : r_computing_model_part.Conditions()) {
            r_condition.GetDofList(condition_dofs, r_process_info);
            for (auto p_dof : condition_dofs) {
                if (equations.insert({&*p_dof, dofs.size()}).second) dofs.push_back(&*p_dof);
            }
        }
        const auto assemble = [&](Matrix& rLHS, Vector& rRHS) {
            rLHS = ZeroMatrix(dofs.size(), dofs.size());
            rRHS = ZeroVector(dofs.size());
            reset_weighted_values();
            for (auto& r_condition : r_computing_model_part.Conditions()) r_condition.AddExplicitContribution(r_process_info);
            ActiveSetUtilities::ComputeNumberOfPairs(r_slave_model_part, r_computing_model_part);
            Matrix condition_lhs;
            Vector condition_rhs;
            for (auto& r_condition : r_computing_model_part.Conditions()) {
                r_condition.GetDofList(condition_dofs, r_process_info);
                r_condition.CalculateLocalSystem(condition_lhs, condition_rhs, r_process_info);
                for (std::size_t i = 0; i < condition_dofs.size(); ++i) {
                    const std::size_t row = equations[&*condition_dofs[i]];
                    rRHS[row] += condition_rhs[i];
                    for (std::size_t j = 0; j < condition_dofs.size(); ++j) rLHS(row, equations[&*condition_dofs[j]]) += condition_lhs(i, j);
                }
            }
        };

        Matrix lhs, other_lhs, difference(dofs.size(), dofs.size());
        Vector rhs, plus, minus;
        assemble(lhs, rhs);
        for (const Node& r_node : *p_slave_facet) KRATOS_EXPECT_EQ(r_node.GetValue(NUMBER_CONTACT_PAIRS), static_cast<int>(number_pairs));
        for (std::size_t j = 0; j < dofs.size(); ++j) {
            increment(*dofs[j], step);
            update_normals();
            assemble(other_lhs, plus);
            increment(*dofs[j], -2.0 * step);
            update_normals();
            assemble(other_lhs, minus);
            increment(*dofs[j], step);
            column(difference, j) = (minus - plus) / (2.0 * step);
        }
        for (std::size_t i = 0; i < dofs.size(); ++i) { // By rows, because the forces are bigger than the rest. The second term is the round-off
            const Vector error = row(lhs, i) - row(difference, i);
            KRATOS_EXPECT_LT(norm_2(error), 1.0e-6 * norm_2(row(lhs, i)) + 1.0e-8 * norm_frobenius(lhs));
        }
    }
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(MortarContactKernelsALMFrictionless, KratosContactStructuralMechanicsFastSuite)
{
    CheckKernels<2, 2, 2, FrictionalCase::FRICTIONLESS>();
    CheckKernels<3, 3, 3, FrictionalCase::FRICTIONLESS>();
    CheckKernels<3, 4, 4, FrictionalCase::FRICTIONLESS>();
    CheckKernels<3, 3, 4, FrictionalCase::FRICTIONLESS>();
    CheckKernels<3, 4, 3, FrictionalCase::FRICTIONLESS>();
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentALMFrictionless, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONLESS>();
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONLESS>();
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONLESS>();
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONLESS>();
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONLESS>();
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONLESS>();
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONLESS>();
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONLESS>();
}

KRATOS_TEST_CASE_IN_SUITE(MortarContactKernelsALMFrictionlessComponents, KratosContactStructuralMechanicsFastSuite)
{
    CheckKernels<2, 2, 2, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckKernels<3, 3, 3, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckKernels<3, 4, 4, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckKernels<3, 3, 4, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckKernels<3, 4, 3, FrictionalCase::FRICTIONLESS_COMPONENTS>();
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentALMFrictionlessComponents, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONLESS_COMPONENTS>();
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONLESS_COMPONENTS>();
}

KRATOS_TEST_CASE_IN_SUITE(MortarContactKernelsPenaltyFrictionless, KratosContactStructuralMechanicsFastSuite)
{
    CheckKernels<2, 2, 2, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckKernels<3, 3, 3, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckKernels<3, 4, 4, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckKernels<3, 3, 4, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckKernels<3, 4, 3, FrictionalCase::FRICTIONLESS_PENALTY>();
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentPenaltyFrictionless, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONLESS_PENALTY>();
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONLESS_PENALTY>();
}

KRATOS_TEST_CASE_IN_SUITE(MortarContactKernelsALMFrictional, KratosContactStructuralMechanicsFastSuite)
{
    CheckKernels<2, 2, 2, FrictionalCase::FRICTIONAL>();
    CheckKernels<3, 3, 3, FrictionalCase::FRICTIONAL>();
    CheckKernels<3, 4, 4, FrictionalCase::FRICTIONAL>();
    CheckKernels<3, 3, 4, FrictionalCase::FRICTIONAL>();
    CheckKernels<3, 4, 3, FrictionalCase::FRICTIONAL>();
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentALMFrictional, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONAL>(true);
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONAL>(true);
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentALMFrictionalNonObjectiveSlip, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONAL>(false);
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONAL>(false);
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentALMFrictionalLinearGeometries, KratosContactStructuralMechanicsFastSuite)
{
    for (const bool objective_slip : {true, false}) {
        CheckTangent<2, 2, 2, FrictionalCase::FRICTIONAL>(objective_slip);
        CheckTangent<3, 3, 3, FrictionalCase::FRICTIONAL>(objective_slip);
        CheckTangent<3, 4, 4, FrictionalCase::FRICTIONAL>(objective_slip);
        CheckTangent<3, 3, 4, FrictionalCase::FRICTIONAL>(objective_slip);
        CheckTangent<3, 4, 3, FrictionalCase::FRICTIONAL>(objective_slip);
    }
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentPenaltyFrictional, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONAL_PENALTY>(true);
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONAL_PENALTY>(true);
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentPenaltyFrictionalNonObjectiveSlip, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangent<2, 3, 3, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<2, 3, 2, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<3, 6, 6, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<3, 6, 3, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<3, 8, 8, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<3, 8, 4, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<3, 9, 9, FrictionalCase::FRICTIONAL_PENALTY>(false);
    CheckTangent<3, 9, 4, FrictionalCase::FRICTIONAL_PENALTY>(false);
}

KRATOS_TEST_CASE_IN_SUITE(QuadraticMortarContactConditionTangentPenaltyFrictionalLinearGeometries, KratosContactStructuralMechanicsFastSuite)
{
    for (const bool objective_slip : {true, false}) {
        CheckTangent<2, 2, 2, FrictionalCase::FRICTIONAL_PENALTY>(objective_slip);
        CheckTangent<3, 3, 3, FrictionalCase::FRICTIONAL_PENALTY>(objective_slip);
        CheckTangent<3, 4, 4, FrictionalCase::FRICTIONAL_PENALTY>(objective_slip);
        CheckTangent<3, 3, 4, FrictionalCase::FRICTIONAL_PENALTY>(objective_slip);
        CheckTangent<3, 4, 3, FrictionalCase::FRICTIONAL_PENALTY>(objective_slip);
    }
}

} // namespace Kratos::Testing
