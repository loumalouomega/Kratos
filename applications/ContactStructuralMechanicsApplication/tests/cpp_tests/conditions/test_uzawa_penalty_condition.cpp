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
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

namespace Kratos::Testing
{
namespace
{

using GeometryType = Geometry<Node>;
using CoordinatesList = std::vector<array_1d<double, 3>>;

constexpr double UzawaTestScaleFactor = 2.5;
constexpr double UzawaTestPenalty = 1.0e3;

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

/**
 * @brief Computes the local system of a pair for a given condition
 * @param rPair The pair definition
 * @param rConditionPrefix The prefix of the condition name
 * @param rMultipliers The normal multiplier of each slave node (negative in compression). If empty, UZAWA_NORMAL_MULTIPLIER is not added to the database
 * @param rActive The slave nodes that are active
 * @param rOffset The gap offset of the pair. If empty, it is not defined
 */
void CalculateUzawaTestSystem(
    const UzawaTestPair& rPair,
    const std::string& rConditionPrefix,
    const std::vector<double>& rMultipliers,
    const std::vector<bool>& rActive,
    Matrix& rLHS,
    Vector& rRHS,
    const Vector& rOffset = Vector()
    )
{
    Model model;
    ModelPart& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_GAP);
    r_model_part.AddNodalSolutionStepVariable(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE);
    if (rMultipliers.size() > 0) r_model_part.AddNodalSolutionStepVariable(UZAWA_NORMAL_MULTIPLIER);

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
        r_node.SetValue(DYNAMIC_FACTOR, 0.8);
        if (rMultipliers.size() > 0) {
            r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) = rMultipliers[i];
            r_node.FastGetSolutionStepValue(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) = rMultipliers[i]/UzawaTestScaleFactor;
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

    p_condition->CalculateLocalSystem(rLHS, rRHS, r_process_info);
    KRATOS_EXPECT_FALSE(p_condition->Is(ISOLATED)); // The pair must be really integrated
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
}

} // namespace Kratos::Testing
