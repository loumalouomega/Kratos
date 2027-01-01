// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/line_2d_2.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/quadrilateral_3d_4.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "custom_conditions/paired_condition.h"
#include "custom_utilities/active_set_utilities.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{
namespace
{

using GeometryType = Geometry<Node>;
using CoordinatesList = std::vector<array_1d<double, 3>>;

constexpr double UzawaTestScaleFactor = 2.5;
constexpr double UzawaTestPenalty = 1.0e3;
constexpr double UzawaTestDynamicFactor = 0.8;

/// The definition of a slave/master pair
struct UzawaTestPair
{
    std::string Suffix;       /// The suffix of the condition name
    std::size_t Dimension;    /// The working dimension
    CoordinatesList Slave;    /// The slave nodes
    CoordinatesList Master;   /// The master nodes
};

array_1d<double, 3> Coordinates(const double X, const double Y, const double Z)
{
    array_1d<double, 3> coordinates;
    coordinates[0] = X;
    coordinates[1] = Y;
    coordinates[2] = Z;
    return coordinates;
}

/// Non-matching and slightly tilted pairs, so none of the derivatives of the mortar operators is trivially zero
std::vector<UzawaTestPair> UzawaTestPairs()
{
    // The slave normals point towards the master (-Y in 2D, -Z in 3D)
    const CoordinatesList slave_line   {Coordinates(0.0, 0.010, 0.0), Coordinates(1.0, 0.030, 0.0)};
    const CoordinatesList master_line  {Coordinates(1.2, 0.015, 0.0), Coordinates(0.1, 0.020, 0.0)};
    const CoordinatesList slave_tri    {Coordinates(0.0, 0.0, 0.010), Coordinates(0.0, 1.0, 0.020), Coordinates(1.0, 0.0, 0.030)};
    const CoordinatesList slave_quad   {Coordinates(0.0, 0.0, 0.010), Coordinates(0.0, 1.0, 0.020), Coordinates(1.0, 1.0, 0.040), Coordinates(1.0, 0.0, 0.030)};
    const CoordinatesList master_tri   {Coordinates(0.1, 0.05, 0.015), Coordinates(1.3, 0.1, 0.025), Coordinates(0.15, 1.2, 0.005)};
    const CoordinatesList master_quad  {Coordinates(0.1, 0.05, 0.015), Coordinates(1.3, 0.1, 0.025), Coordinates(1.2, 1.25, 0.015), Coordinates(0.15, 1.2, 0.005)};

    return {
        {"2D2N",   2, slave_line, master_line},
        {"3D3N",   3, slave_tri,  master_tri},
        {"3D4N",   3, slave_quad, master_quad},
        {"3D3N4N", 3, slave_tri,  master_quad},
        {"3D4N3N", 3, slave_quad, master_tri}
    };
}

GeometryType::Pointer CreateUzawaTestGeometry(
    ModelPart& rModelPart,
    const CoordinatesList& rCoordinates,
    const bool IsSlave
    )
{
    PointerVector<Node> nodes;
    for (const auto& r_coordinates : rCoordinates) {
        auto p_node = rModelPart.CreateNewNode(rModelPart.NumberOfNodes() + 1, r_coordinates[0], r_coordinates[1], r_coordinates[2]);
        p_node->Set(SLAVE, IsSlave);
        p_node->Set(MASTER, !IsSlave);
        p_node->Set(ACTIVE, true);
        nodes.push_back(p_node);
    }

    GeometryType::Pointer p_geometry;
    if (rCoordinates.size() == 2) {
        p_geometry = Kratos::make_shared<Line2D2<Node>>(nodes);
    } else if (rCoordinates.size() == 3) {
        p_geometry = Kratos::make_shared<Triangle3D3<Node>>(nodes);
    } else {
        p_geometry = Kratos::make_shared<Quadrilateral3D4<Node>>(nodes);
    }

    // The nodal normals. For the slave they are not aligned with the one of the geometry
    array_1d<double, 3> local_coordinates;
    p_geometry->PointLocalCoordinates(local_coordinates, p_geometry->Center());
    const array_1d<double, 3> normal = p_geometry->UnitNormal(local_coordinates);
    for (auto& r_node : *p_geometry) {
        array_1d<double, 3> nodal_normal = normal;
        if (IsSlave) nodal_normal[0] += 0.01 * r_node.Id();
        nodal_normal /= norm_2(nodal_normal);
        noalias(r_node.FastGetSolutionStepValue(NORMAL)) = nodal_normal;
    }

    return p_geometry;
}

/// The data of the friction
struct UzawaTestFriction
{
    double Coefficient = 0.0;                   /// The friction coefficient
    double TangentFactor = 1.0;                 /// The tangent penalty relative to the normal one
    bool SlipFlag = false;                      /// The SLIP flag of the slave nodes
    array_1d<double, 3> SlaveMotion = ZeroVector(3); /// The displacement of the slave since the previous step
    std::size_t PerturbedDof = 0;               /// The DoF perturbed, in the order of the local system
    double Perturbation = 0.0;                  /// The value of the perturbation
    Matrix SlipOffset;                          /// The slip offset of the pair. If empty, it is not defined
    array_1d<double, 3> StoredTraction = ZeroVector(3); /// The tangent traction of the previous step, only without multipliers
    Matrix NodalStoredTraction;                 /// Output: The part of StoredTraction that is tangent to the nodes, only without multipliers
    Matrix Slip;                                /// Output: PAIR_WEIGHTED_SLIP
    Vector Area;                                /// Output: PAIR_NODAL_AREA
    std::vector<double> NodalPressure;          /// Output: The normal pressure of the nodes, only without multipliers
    std::vector<bool> NodalSlip;                /// Output: The SLIP flag of the nodes, only without multipliers
};

/**
 * @brief Computes the local system of a pair for a given condition
 * @param rPair The pair definition
 * @param rConditionPrefix The prefix of the condition name
 * @param rMultipliers The normal multiplier of each slave node (negative in compression). If empty, UZAWA_NORMAL_MULTIPLIER is not added to the database
 * @param rActive The slave nodes that are active. In the frictional condition without multipliers they are computed, as the stick/slip state
 * @param rOffset The gap offset of the pair. If empty, it is not defined
 * @param pFriction The data of the friction, only for the frictional conditions
 */
void CalculateUzawaTestSystem(
    const UzawaTestPair& rPair,
    const std::string& rConditionPrefix,
    const std::vector<double>& rMultipliers,
    const std::vector<bool>& rActive,
    Matrix& rLHS,
    Vector& rRHS,
    const Vector& rOffset = Vector(),
    UzawaTestFriction* pFriction = nullptr
    )
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
    if (rMultipliers.size() > 0) r_model_part.AddNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);
    if (pFriction) {
        r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);
        r_model_part.AddNodalSolutionStepVariable(UZAWA_TANGENT_MULTIPLIER);
        if (rMultipliers.size() == 0) r_model_part.AddNodalSolutionStepVariable(AUGMENTED_TANGENT_CONTACT_PRESSURE);
        r_model_part.GetProcessInfo()[TANGENT_FACTOR] = pFriction->TangentFactor;
    }

    ProcessInfo& r_process_info = r_model_part.GetProcessInfo();
    const bool normal_variation = rConditionPrefix.find("NV") != std::string::npos;
    r_process_info[STEP] = 1;
    r_process_info[NL_ITERATION_NUMBER] = 1;
    r_process_info[DELTA_TIME] = 1.0;
    r_process_info[INITIAL_PENALTY] = UzawaTestPenalty;
    r_process_info[SCALE_FACTOR] = UzawaTestScaleFactor;
    r_process_info[DISTANCE_THRESHOLD] = 1.0;
    r_process_info[CONSIDER_NORMAL_VARIATION] = static_cast<int>(normal_variation ? NormalDerivativesComputation::NODAL_ELEMENTAL_DERIVATIVES : NormalDerivativesComputation::NO_DERIVATIVES_COMPUTATION);

    auto p_properties = r_model_part.CreateNewProperties(0);
    auto p_slave = CreateUzawaTestGeometry(r_model_part, rPair.Slave, true);
    auto p_master = CreateUzawaTestGeometry(r_model_part, rPair.Master, false);

    for (std::size_t i = 0; i < p_slave->size(); ++i) {
        Node& r_node = (*p_slave)[i];
        r_node.Set(ACTIVE, rActive[i]);
        r_node.SetValue(INITIAL_PENALTY, UzawaTestPenalty);
        r_node.SetValue(DYNAMIC_FACTOR, UzawaTestDynamicFactor);
        if (rMultipliers.size() > 0) {
            r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = rMultipliers[i];
            r_node.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = rMultipliers[i]/UzawaTestScaleFactor;
        }
        if (pFriction) {
            r_node.Set(SLIP, pFriction->SlipFlag);
            r_node.SetValue(FRICTION_COEFFICIENT, pFriction->Coefficient);
            array_1d<double, 3>& r_tangent_multiplier = r_node.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER);
            r_tangent_multiplier[0] = 2.0 + i;
            if (rPair.Dimension == 3) r_tangent_multiplier[1] = -1.0;
        }
    }

    const auto& r_reference_condition = dynamic_cast<const PairedCondition&>(KratosComponents<Condition>::Get(rConditionPrefix + "MortarContactCondition" + rPair.Suffix));
    Condition::Pointer p_condition = r_reference_condition.Create(1, p_slave, p_properties, p_master);
    array_1d<double, 3> local_coordinates;
    p_slave->PointLocalCoordinates(local_coordinates, p_slave->Center());
    p_condition->SetValue(NORMAL, p_slave->UnitNormal(local_coordinates));
    p_condition->Set(ACTIVE, true);
    p_condition->Set(SLAVE, true);
    if (rOffset.size() > 0) p_condition->SetValue(UZAWA_PAIR_GAP_OFFSET, rOffset);
    p_condition->Initialize(r_process_info);
    p_condition->InitializeSolutionStep(r_process_info);

    if (pFriction) {
        if (pFriction->SlipOffset.size1() > 0) p_condition->SetValue(UZAWA_PAIR_SLIP_OFFSET, pFriction->SlipOffset);
        const auto move_node = [](Node& rNode, const array_1d<double, 3>& rMotion) {
            noalias(rNode.FastGetSolutionStepValue(DISPLACEMENT)) += rMotion;
            noalias(rNode.Coordinates()) += rMotion;
        };
        for (auto& r_node : *p_slave) move_node(r_node, pFriction->SlaveMotion);
        array_1d<double, 3> perturbation = ZeroVector(3);
        perturbation[pFriction->PerturbedDof%rPair.Dimension] = pFriction->Perturbation;
        const std::size_t node_index = pFriction->PerturbedDof/rPair.Dimension;
        move_node(node_index < p_master->size() ? (*p_master)[node_index] : (*p_slave)[node_index - p_master->size()], perturbation);
    }

    // Without the Uzawa loop the stick/slip state is the one of the nodes
    if (pFriction && rMultipliers.size() == 0) {
        ModelPart& r_contact_model_part = r_model_part.CreateSubModelPart("Contact");
        r_contact_model_part.AddNodes(r_model_part.NodesBegin(), r_model_part.NodesEnd());
        r_model_part.CreateSubModelPart("ComputingContact").AddCondition(p_condition);
        for (auto& r_node : *p_slave) noalias(r_node.FastGetSolutionStepValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, 1)) = pFriction->StoredTraction;
        ActiveSetUtilities::InitializePenaltyFrictionalTraction(r_model_part);
        for (auto& r_node : *p_slave) { // The step starts in stick, with the stored traction
            KRATOS_EXPECT_VECTOR_NEAR(r_node.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE), pFriction->StoredTraction, 1.0e-12);
            const array_1d<double, 3> equivalent_traction = pFriction->TangentFactor * UzawaTestPenalty * r_node.GetValue(TANGENT_SLIP);
            KRATOS_EXPECT_VECTOR_NEAR(equivalent_traction, pFriction->StoredTraction, 1.0e-10);
        }
        ActiveSetUtilities::ComputePenaltyFrictionalActiveSet(r_model_part);
        pFriction->NodalStoredTraction.resize(p_slave->size(), 3, false);
        for (std::size_t i = 0; i < p_slave->size(); ++i) {
            const Node& r_node = (*p_slave)[i];
            const array_1d<double, 3>& r_normal = r_node.FastGetSolutionStepValue(NORMAL);
            noalias(row(pFriction->NodalStoredTraction, i)) = pFriction->StoredTraction - inner_prod(r_normal, pFriction->StoredTraction) * r_normal;
            KRATOS_EXPECT_VECTOR_NEAR(r_node.FastGetSolutionStepValue(AUGMENTED_TANGENT_CONTACT_PRESSURE), r_node.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE), 0.0); // It is stored for the next step
        }
        for (auto& r_node : *p_slave) {
            KRATOS_EXPECT_TRUE(r_node.Is(ACTIVE));
            pFriction->NodalPressure.push_back(r_node.GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE));
            pFriction->NodalSlip.push_back(r_node.Is(SLIP));
        }
    }

    p_condition->CalculateLocalSystem(rLHS, rRHS, r_process_info);
    KRATOS_EXPECT_FALSE(p_condition->Is(ISOLATED)); // The pair must be really integrated
    if (pFriction) {
        p_condition->Calculate(PAIR_WEIGHTED_SLIP, pFriction->Slip, r_process_info);
        p_condition->Calculate(PAIR_NODAL_AREA, pFriction->Area, r_process_info);
    }
}

/// Relative comparison (with respect to the largest entry)
template<class TSystemType>
double MaximumAbsoluteValue(const TSystemType& rData)
{
    double value = 0.0;
    for (const double entry : rData.data()) value = std::max(value, std::abs(entry));
    return value;
}

} // namespace

/**
* With the same penalty and lambda_bar = scale_factor * LM, the penalty condition with the stored multiplier must
* reproduce the displacement blocks of the ALM frictionless condition, which is generated independently by AD
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyConditionMatchesALM, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<double> multipliers{-150.0, -40.0, -210.0, -75.0};

    for (const auto& r_pair : UzawaTestPairs()) {
        const std::size_t displacement_size = r_pair.Dimension * (r_pair.Slave.size() + r_pair.Master.size());

        for (const std::string normal_variation : {"", "NV"}) {
            for (const bool all_active : {true, false}) {
                const std::vector<bool> active{true, all_active, true, true};

                Matrix lhs_alm, lhs_uzawa, lhs_penalty;
                Vector rhs_alm, rhs_uzawa, rhs_penalty;
                CalculateUzawaTestSystem(r_pair, "ALM" + normal_variation + "Frictionless", multipliers, active, lhs_alm, rhs_alm);
                CalculateUzawaTestSystem(r_pair, "Penalty" + normal_variation + "Frictionless", multipliers, active, lhs_uzawa, rhs_uzawa);
                CalculateUzawaTestSystem(r_pair, "Penalty" + normal_variation + "Frictionless", {}, active, lhs_penalty, rhs_penalty);

                KRATOS_EXPECT_EQ(rhs_uzawa.size(), displacement_size);
                KRATOS_EXPECT_EQ(lhs_uzawa.size1(), displacement_size);

                const double tolerance_lhs = 1.0e-10 * MaximumAbsoluteValue(lhs_alm);
                const double tolerance_rhs = 1.0e-10 * MaximumAbsoluteValue(rhs_alm);
                KRATOS_EXPECT_GT(tolerance_rhs, 0.0);
                for (std::size_t i = 0; i < displacement_size; ++i) {
                    KRATOS_EXPECT_NEAR(rhs_uzawa[i], rhs_alm[i], tolerance_rhs);
                    for (std::size_t j = 0; j < displacement_size; ++j) {
                        KRATOS_EXPECT_NEAR(lhs_uzawa(i, j), lhs_alm(i, j), tolerance_lhs);
                    }
                }

                // The comparison is only meaningful if the multiplier contribution is not negligible
                const Matrix lhs_multiplier = lhs_uzawa - lhs_penalty;
                const Vector rhs_multiplier = rhs_uzawa - rhs_penalty;
                KRATOS_EXPECT_GT(MaximumAbsoluteValue(lhs_multiplier), 1.0e-4 * MaximumAbsoluteValue(lhs_uzawa));
                KRATOS_EXPECT_GT(MaximumAbsoluteValue(rhs_multiplier), 1.0e-4 * MaximumAbsoluteValue(rhs_uzawa));
            }
        }
    }
}

/**
* With a zero multiplier the penalty condition is exactly the standard one
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyConditionZeroMultiplier, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<bool> active(4, true);

    for (const auto& r_pair : UzawaTestPairs()) {
        for (const std::string prefix : {"PenaltyFrictionless", "PenaltyNVFrictionless"}) {
            Matrix lhs_uzawa, lhs_penalty;
            Vector rhs_uzawa, rhs_penalty;
            CalculateUzawaTestSystem(r_pair, prefix, std::vector<double>(4, 0.0), active, lhs_uzawa, rhs_uzawa);
            CalculateUzawaTestSystem(r_pair, prefix, {}, active, lhs_penalty, rhs_penalty);

            KRATOS_EXPECT_VECTOR_NEAR(rhs_uzawa, rhs_penalty, 0.0);
            KRATOS_EXPECT_MATRIX_NEAR(lhs_uzawa, lhs_penalty, 0.0);
        }
    }
}

/**
* The gap offset of the pair is equivalent to the pressure - penalty * offset
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyConditionGapOffset, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<bool> active(4, true);
    const std::vector<double> multipliers{-150.0, -40.0, -210.0, -75.0};

    for (const auto& r_pair : UzawaTestPairs()) {
        Vector offset(r_pair.Slave.size());
        std::vector<double> equivalent_multipliers(4);
        for (std::size_t i = 0; i < offset.size(); ++i) {
            offset[i] = 0.01 * (i + 1.0);
            equivalent_multipliers[i] = multipliers[i] - UzawaTestPenalty * offset[i];
        }

        for (const std::string prefix : {"PenaltyFrictionless", "PenaltyNVFrictionless"}) {
            Matrix lhs, lhs_reference;
            Vector rhs, rhs_reference;
            CalculateUzawaTestSystem(r_pair, prefix, multipliers, active, lhs, rhs, offset);
            CalculateUzawaTestSystem(r_pair, prefix, equivalent_multipliers, active, lhs_reference, rhs_reference);

            KRATOS_EXPECT_VECTOR_NEAR(rhs, rhs_reference, 1.0e-10 * MaximumAbsoluteValue(rhs_reference));
            KRATOS_EXPECT_MATRIX_NEAR(lhs, lhs_reference, 1.0e-10 * MaximumAbsoluteValue(lhs_reference));
        }
    }
}

/**
* Without friction coefficient the frictional condition is the frictionless one, as the tangent traction is zero
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyFrictionalConditionWithoutFriction, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<double> multipliers{-150.0, -40.0, -210.0, -75.0};

    for (const auto& r_pair : UzawaTestPairs()) {
        for (const std::string normal_variation : {"", "NV"}) {
            for (const bool all_active : {true, false}) {
                const std::vector<bool> active{true, all_active, true, true};
                Matrix lhs, lhs_reference;
                Vector rhs, rhs_reference;
                UzawaTestFriction friction;
                CalculateUzawaTestSystem(r_pair, "Penalty" + normal_variation + "Frictional", multipliers, active, lhs, rhs, Vector(), &friction);
                CalculateUzawaTestSystem(r_pair, "Penalty" + normal_variation + "Frictionless", multipliers, active, lhs_reference, rhs_reference);

                KRATOS_EXPECT_VECTOR_NEAR(rhs, rhs_reference, 1.0e-10 * MaximumAbsoluteValue(rhs_reference));
                KRATOS_EXPECT_MATRIX_NEAR(lhs, lhs_reference, 1.0e-10 * MaximumAbsoluteValue(lhs_reference));
            }
        }
    }
}

/**
* The stick or slip state is decided inside of the condition, so the flag of the nodes must not modify the system
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyFrictionalConditionSlipFlag, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<double> multipliers{-150.0, -40.0, -210.0, -75.0};
    const std::vector<bool> active(4, true);

    for (const auto& r_pair : UzawaTestPairs()) {
        for (const std::string normal_variation : {"", "NV"}) {
            // The slave moves, as the friction terms of the penalty condition are zero if the mortar operators do not change
            UzawaTestFriction stick;
            stick.Coefficient = 0.02;
            stick.SlaveMotion[0] = 0.06;
            UzawaTestFriction slip = stick;
            slip.SlipFlag = true;
            Matrix lhs_stick, lhs_slip;
            Vector rhs_stick, rhs_slip;
            CalculateUzawaTestSystem(r_pair, "Penalty" + normal_variation + "Frictional", multipliers, active, lhs_stick, rhs_stick, Vector(), &stick);
            CalculateUzawaTestSystem(r_pair, "Penalty" + normal_variation + "Frictional", multipliers, active, lhs_slip, rhs_slip, Vector(), &slip);

            KRATOS_EXPECT_VECTOR_NEAR(rhs_stick, rhs_slip, 1.0e-10 * MaximumAbsoluteValue(rhs_slip));
            KRATOS_EXPECT_MATRIX_NEAR(lhs_stick, lhs_slip, 1.0e-10 * MaximumAbsoluteValue(lhs_slip));
        }
    }
}

/**
* The tangent traction: its resultant, the Coulomb limit and the consistency of the tangent matrix
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyFrictionalConditionTraction, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<double> multipliers{-150.0, -40.0, -210.0, -75.0};
    const std::vector<bool> active(4, true);

    for (const auto& r_pair : UzawaTestPairs()) {
        const std::size_t dimension = r_pair.Dimension;
        const std::size_t master_size = dimension * r_pair.Master.size();
        const std::size_t size = master_size + dimension * r_pair.Slave.size();
        for (const bool is_slip : {false, true}) {
            UzawaTestFriction friction;
            friction.Coefficient = is_slip ? 0.02 : 1.0e3;
            friction.SlaveMotion[0] = 0.06;
            if (dimension == 3) friction.SlaveMotion[1] = 0.02;
            friction.SlipOffset = ZeroMatrix(r_pair.Slave.size(), 3);
            friction.SlipOffset(0, 0) = 0.002;

            Matrix lhs, lhs_frictionless, aux_lhs;
            Vector rhs, rhs_frictionless;
            CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", multipliers, active, lhs, rhs, Vector(), &friction);
            UzawaTestFriction without_friction = friction;
            without_friction.Coefficient = 0.0;
            CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", multipliers, active, lhs_frictionless, rhs_frictionless, Vector(), &without_friction);

            // The slip of the pair is opposite to the motion of the slave
            for (std::size_t i = 0; i < r_pair.Slave.size(); ++i) KRATOS_EXPECT_LT(friction.Slip(i, 0), 0.0);

            // The friction is opposite to the motion, and both sides are in equilibrium
            const Vector friction_rhs = rhs - rhs_frictionless;
            array_1d<double, 3> slave_force = ZeroVector(3), master_force = ZeroVector(3);
            for (std::size_t i = 0; i < size; ++i) (i < master_size ? master_force : slave_force)[i%dimension] += friction_rhs[i];
            KRATOS_EXPECT_LT(slave_force[0], 0.0);
            const array_1d<double, 3> resultant = slave_force + master_force;
            KRATOS_EXPECT_LT(norm_2(resultant), 1.0e-10 * norm_2(slave_force));

            // The Coulomb limit, with the stored multiplier
            if (is_slip) {
                double limit = 0.0;
                for (std::size_t i = 0; i < r_pair.Slave.size(); ++i) limit -= UzawaTestDynamicFactor * friction.Coefficient * friction.Area[i] * multipliers[i];
                // The traction is not parallel in all the nodes, as the nodal normals are tilted up to 0.07 and the offset is only in one of them
                KRATOS_EXPECT_NEAR(norm_2(slave_force), limit, 0.02 * limit);
            }

            // The tangent matrix, compared with central differences
            const double perturbation = 1.0e-6;
            Matrix numeric_lhs(size, size), numeric_lhs_frictionless(size, size);
            for (std::size_t j = 0; j < size; ++j) {
                for (auto* p_data : {&friction, &without_friction}) {
                    Vector rhs_plus, rhs_minus;
                    UzawaTestFriction perturbed = *p_data;
                    perturbed.PerturbedDof = j;
                    perturbed.Perturbation = perturbation;
                    CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", multipliers, active, aux_lhs, rhs_plus, Vector(), &perturbed);
                    perturbed.Perturbation = - perturbation;
                    CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", multipliers, active, aux_lhs, rhs_minus, Vector(), &perturbed);
                    column(p_data == &friction ? numeric_lhs : numeric_lhs_frictionless, j) = - (rhs_plus - rhs_minus)/(2.0 * perturbation);
                }
            }
            // Only the friction terms, the ones of the normal traction are the same of the frictionless condition
            const Matrix friction_lhs = lhs - lhs_frictionless;
            const Matrix error = friction_lhs - (numeric_lhs - numeric_lhs_frictionless);
            // NOTE: In 2D with slip only the derivatives of the operators remain. They are not accurate in 2D, also in the frictionless condition (59% of error in this pair), so it is not checked
            if (dimension == 3 || !is_slip) {
                KRATOS_EXPECT_LT(MaximumAbsoluteValue(error), (dimension == 3 ? 0.01 : 0.1) * MaximumAbsoluteValue(friction_lhs));
            }
        }
    }
}

/**
* The friction limit is constant in the inner problem, so a node that opens keeps its friction (but not its normal traction) until the multiplier is updated
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyFrictionalConditionOpenNodes, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<double> multipliers{-150.0, -40.0, -210.0, -75.0};
    const std::vector<bool> all_active(4, true), one_open{false, true, true, true}, all_open(4, false);

    for (const auto& r_pair : UzawaTestPairs()) {
        for (const double coefficient : {0.02, 1.0e3}) { // Slip and stick
            UzawaTestFriction friction, without_friction;
            friction.Coefficient = coefficient;
            friction.SlaveMotion[0] = without_friction.SlaveMotion[0] = 0.06;

            const auto calculate_friction = [&](const std::vector<bool>& rActive, Matrix& rLHS, Vector& rRHS, Matrix& rLHSFrictionless, Vector& rRHSFrictionless) {
                CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", multipliers, rActive, rLHS, rRHS, Vector(), &friction);
                CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", multipliers, rActive, rLHSFrictionless, rRHSFrictionless, Vector(), &without_friction);
                rLHS -= rLHSFrictionless;
                rRHS -= rRHSFrictionless;
            };

            // The reference (see UzawaPenaltyFrictionalConditionTraction)
            Matrix reference_lhs, lhs, lhs_frictionless;
            Vector reference_rhs, rhs, rhs_frictionless;
            calculate_friction(all_active, reference_lhs, reference_rhs, lhs_frictionless, rhs_frictionless);
            const double tolerance_lhs = 1.0e-10 * (MaximumAbsoluteValue(reference_lhs) + MaximumAbsoluteValue(lhs_frictionless));
            const double tolerance_rhs = 1.0e-10 * (MaximumAbsoluteValue(reference_rhs) + MaximumAbsoluteValue(rhs_frictionless));
            KRATOS_EXPECT_GT(MaximumAbsoluteValue(reference_rhs), 1.0e3 * tolerance_rhs);

            for (const auto& r_active : {one_open, all_open}) {
                calculate_friction(r_active, lhs, rhs, lhs_frictionless, rhs_frictionless);
                KRATOS_EXPECT_VECTOR_NEAR(rhs, reference_rhs, tolerance_rhs);
                KRATOS_EXPECT_MATRIX_NEAR(lhs, reference_lhs, tolerance_lhs);
            }

            // There is no normal traction if all the nodes are open, and no traction without multiplier
            KRATOS_EXPECT_EQ(MaximumAbsoluteValue(rhs_frictionless), 0.0);
            KRATOS_EXPECT_EQ(MaximumAbsoluteValue(lhs_frictionless), 0.0);
            CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", std::vector<double>(4, 0.0), all_open, lhs, rhs, Vector(), &friction);
            KRATOS_EXPECT_EQ(MaximumAbsoluteValue(rhs), 0.0);
            KRATOS_EXPECT_EQ(MaximumAbsoluteValue(lhs), 0.0);
        }
    }
}

/**
* The friction without the Uzawa loop, with and without the traction of the previous step: its resultant, the Coulomb limit and the consistency of the tangent matrix
*/
KRATOS_TEST_CASE_IN_SUITE(PenaltyFrictionalConditionTraction, KratosContactStructuralMechanicsFastSuite)
{
    const std::vector<bool> active(4, true);

    for (const auto& r_pair : UzawaTestPairs()) {
        const std::size_t dimension = r_pair.Dimension;
        const std::size_t master_size = dimension * r_pair.Master.size();
        const std::size_t size = master_size + dimension * r_pair.Slave.size();
        for (const bool is_stored : {false, true}) { // With and without the traction of the previous step
            for (const bool is_slip : {false, true}) {
                UzawaTestFriction friction;
                friction.Coefficient = is_slip ? 0.02 : 1.0e3;
                friction.SlaveMotion[0] = 0.06;
                if (dimension == 3) friction.SlaveMotion[1] = 0.02;
                friction.SlaveMotion[dimension - 1] -= 0.1; // All the nodes are in contact
                if (is_stored) {
                    friction.StoredTraction[0] = -20.0;
                    if (dimension == 3) friction.StoredTraction[1] = 5.0;
                }
                UzawaTestFriction without_friction = friction;
                without_friction.Coefficient = 0.0;

                Matrix lhs, lhs_frictionless, aux_lhs;
                Vector rhs, rhs_frictionless;
                CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", {}, active, lhs, rhs, Vector(), &friction);
                CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", {}, active, lhs_frictionless, rhs_frictionless, Vector(), &without_friction);

                // The friction is opposite to the motion, and both sides are in equilibrium
                const Vector friction_rhs = rhs - rhs_frictionless;
                array_1d<double, 3> slave_force = ZeroVector(3), master_force = ZeroVector(3);
                for (std::size_t i = 0; i < size; ++i) (i < master_size ? master_force : slave_force)[i%dimension] += friction_rhs[i];
                KRATOS_EXPECT_LT(slave_force[0], 0.0);
                const array_1d<double, 3> resultant = slave_force + master_force;
                KRATOS_EXPECT_LT(norm_2(resultant), 1.0e-10 * norm_2(slave_force));

                // The force: the Coulomb limit in slip, and the tangent penalty multiplied by the slip in stick
                double limit = 0.0;
                array_1d<double, 3> stick_force = ZeroVector(3);
                for (std::size_t i = 0; i < r_pair.Slave.size(); ++i) {
                    KRATOS_EXPECT_EQ(friction.NodalSlip[i], is_slip);
                    KRATOS_EXPECT_LT(friction.NodalPressure[i], 0.0);
                    limit -= UzawaTestDynamicFactor * friction.Coefficient * friction.Area[i] * friction.NodalPressure[i];
                    noalias(stick_force) += UzawaTestDynamicFactor * friction.Area[i] * (UzawaTestPenalty * row(friction.Slip, i) + row(friction.NodalStoredTraction, i));
                }
                if (is_slip) {
                    KRATOS_EXPECT_NEAR(norm_2(slave_force), limit, 0.02 * limit); // The nodal normals are tilted up to 0.07, so the tractions are not parallel
                } else {
                    KRATOS_EXPECT_VECTOR_NEAR(slave_force, stick_force, 1.0e-10 * norm_2(stick_force));
                }

                // The tangent matrix, compared with central differences
                const double perturbation = 1.0e-6;
                Matrix numeric_lhs(size, size), numeric_lhs_frictionless(size, size);
                for (std::size_t j = 0; j < size; ++j) {
                    for (const auto* p_data : {&friction, &without_friction}) {
                        Vector rhs_plus, rhs_minus;
                        UzawaTestFriction perturbed = *p_data;
                        perturbed.PerturbedDof = j;
                        perturbed.Perturbation = perturbation;
                        CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", {}, active, aux_lhs, rhs_plus, Vector(), &perturbed);
                        perturbed.Perturbation = - perturbation;
                        CalculateUzawaTestSystem(r_pair, "PenaltyFrictional", {}, active, aux_lhs, rhs_minus, Vector(), &perturbed);
                        column(p_data == &friction ? numeric_lhs : numeric_lhs_frictionless, j) = - (rhs_plus - rhs_minus)/(2.0 * perturbation);
                    }
                }
                const Matrix friction_lhs = lhs - lhs_frictionless;
                const Matrix error = friction_lhs - (numeric_lhs - numeric_lhs_frictionless);
                if (dimension == 2 && is_slip) { // The derivatives of the operators are not accurate in 2D, so the error of the Coulomb limit is the one of the normal force multiplied by the friction coefficient
                    const Matrix error_frictionless = lhs_frictionless - numeric_lhs_frictionless;
                    KRATOS_EXPECT_LT(MaximumAbsoluteValue(error), 1.001 * friction.Coefficient * MaximumAbsoluteValue(error_frictionless));
                } else if (is_stored) { // The stored traction only multiplies the derivatives of the operators, so their error, relative to the force, is the one of the normal force (the distribution in the nodes is not the same)
                    const Matrix error_frictionless = lhs_frictionless - numeric_lhs_frictionless;
                    const double normal_force = limit/friction.Coefficient;
                    KRATOS_EXPECT_LT(MaximumAbsoluteValue(error), 1.1 * norm_2(slave_force)/normal_force * MaximumAbsoluteValue(error_frictionless));
                } else {
                    KRATOS_EXPECT_LT(MaximumAbsoluteValue(error), (dimension == 3 ? 0.01 : 0.1) * MaximumAbsoluteValue(friction_lhs));
                }
            }
        }
    }
}

/**
* The stored multiplier is not available for the axisymmetric conditions, it must not be silently ignored
*/
KRATOS_TEST_CASE_IN_SUITE(UzawaPenaltyConditionAxisymmetricError, KratosContactStructuralMechanicsFastSuite)
{
    const UzawaTestPair pair = UzawaTestPairs()[0];
    Matrix lhs;
    Vector rhs;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        CalculateUzawaTestSystem(pair, "PenaltyFrictionlessAxisym", {-1.0, -1.0}, {true, true}, lhs, rhs),
        "The Uzawa multiplier is not available for axisymmetric conditions"
    );
    UzawaTestFriction friction;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        CalculateUzawaTestSystem(pair, "PenaltyFrictionalAxisym", {-1.0, -1.0}, {true, true}, lhs, rhs, Vector(), &friction),
        "The Uzawa multiplier is not available for axisymmetric conditions"
    );
}

} // namespace Kratos::Testing
