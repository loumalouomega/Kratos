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
#include "spaces/default_spaces.h"

// Application includes
#include "contact_structural_mechanics_application_variables.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"

// Convergence criterias
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_contact_criteria.h"
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_mixed_contact_criteria.h"
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_residual_contact_criteria.h"
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_frictional_contact_criteria.h"
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_mixed_frictional_contact_criteria.h"
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_residual_frictional_contact_criteria.h"

namespace Kratos::Testing
{

using SparseSpaceType = TDefaultSparseSpace<double>;
using LocalSpaceType = TDefaultDenseSpace<double>;

/**
* Checks the convergence of a node with displacement and multiplier, both with normal and tangent components, depending on its solution and increment
*/
template<class TCriteria>
bool CheckIncrementConvergence(
    const double Solution,
    const double Increment,
    const bool Slip
    )
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);

    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    p_node->FastGetSolutionStepValue(NORMAL_X) = 1.0;
    p_node->SetValue(FRICTION_COEFFICIENT, 0.5);
    p_node->Set(SLIP, Slip);

    const std::vector<const Variable<double>*> variables = {&DISPLACEMENT_X, &DISPLACEMENT_Y, &VECTOR_LAGRANGE_MULTIPLIER_X, &VECTOR_LAGRANGE_MULTIPLIER_Y};
    ModelPart::DofsArrayType dof_set;
    for (std::size_t i = 0; i < variables.size(); ++i) {
        auto p_dof = p_node->pAddDof(*variables[i]);
        p_dof->SetEquationId(i);
        p_dof->GetSolutionStepValue() = Solution;
        dof_set.push_back(p_dof);
    }
    dof_set.Sort();

    SparseSpaceType::MatrixType A(4, 4);
    SparseSpaceType::VectorType Dx(4), b(4);
    SparseSpaceType::Set(Dx, Increment);
    SparseSpaceType::SetToZero(b);
    TCriteria criteria(Parameters(R"({})")); // The tolerances are 1.0e-4 (relative) and 1.0e-9 (absolute)
    criteria.SetEchoLevel(0);
    criteria.InitializeSolutionStep(r_model_part, dof_set, A, Dx, b);
    return criteria.PostCriteria(r_model_part, dof_set, A, Dx, b);
}

/**
* Checks that the increments are compared with the tolerances, no matter how small they are
*/
template<class TCriteria>
void TestSmallIncrements()
{
    for (const bool slip : {false, true}) {
        // The solution does not change, or its change is negligible
        KRATOS_EXPECT_TRUE(CheckIncrementConvergence<TCriteria>(1.0, 0.0, slip));
        KRATOS_EXPECT_TRUE(CheckIncrementConvergence<TCriteria>(1.0, 1.0e-9, slip));
        KRATOS_EXPECT_TRUE(CheckIncrementConvergence<TCriteria>(0.0, 0.0, slip));

        // The change is relevant, also if the solution is small
        KRATOS_EXPECT_FALSE(CheckIncrementConvergence<TCriteria>(1.0, 1.0e-2, slip));
        KRATOS_EXPECT_FALSE(CheckIncrementConvergence<TCriteria>(1.0e-6, 1.0e-8, slip));
    }
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierContactCriteriaSmallIncrements, KratosContactStructuralMechanicsFastSuite)
{
    TestSmallIncrements<DisplacementLagrangeMultiplierContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierMixedContactCriteriaSmallIncrements, KratosContactStructuralMechanicsFastSuite)
{
    TestSmallIncrements<DisplacementLagrangeMultiplierMixedContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierFrictionalContactCriteriaSmallIncrements, KratosContactStructuralMechanicsFastSuite)
{
    TestSmallIncrements<DisplacementLagrangeMultiplierFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierMixedFrictionalContactCriteriaSmallIncrements, KratosContactStructuralMechanicsFastSuite)
{
    TestSmallIncrements<DisplacementLagrangeMultiplierMixedFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

/**
* Checks that each block (displacement and multipliers) of a criterion is compared with its own tolerances, with the two constructors
* @param rKeys The settings with the relative and absolute tolerances of the displacement, rotation and multiplier blocks. The multiplier has one block, or three (normal, stick and slip) in the frictional criteria
*/
template<class TCriteria>
void TestTolerances(const std::vector<std::string>& rKeys)
{
    constexpr bool is_frictional = std::is_constructible_v<TCriteria, double, double, double, double, double, double, double, double, double, double, double>;
    for (const bool slip : {false, true}) {
        Model this_model;
        ModelPart& r_model_part = this_model.CreateModelPart("Main", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
        r_model_part.AddNodalSolutionStepVariable(NORMAL);

        auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
        p_node->FastGetSolutionStepValue(NORMAL_X) = 1.0;
        p_node->SetValue(FRICTION_COEFFICIENT, 0.5);
        p_node->Set(SLIP, slip);

        // One DoF for each block
        const std::vector<const Variable<double>*> variables = {&DISPLACEMENT_X, &VECTOR_LAGRANGE_MULTIPLIER_X, &VECTOR_LAGRANGE_MULTIPLIER_Y};
        const std::vector<std::size_t> blocks = {0, 2, !is_frictional ? std::size_t(2) : slip ? std::size_t(4) : std::size_t(3)};
        ModelPart::DofsArrayType dof_set;
        for (std::size_t i = 0; i < variables.size(); ++i) {
            auto p_dof = p_node->pAddDof(*variables[i]);
            p_dof->SetEquationId(i);
            p_dof->GetSolutionStepValue() = 1.0;
            dof_set.push_back(p_dof);
        }
        dof_set.Sort();

        // Only one of the blocks has a relevant error, in the second iteration
        const auto check_convergence = [&](TCriteria& rCriteria, const std::size_t ErrorDof) -> bool {
            SparseSpaceType::MatrixType A(3, 3);
            SparseSpaceType::VectorType error(3);
            SparseSpaceType::Set(error, 1.0);
            rCriteria.SetEchoLevel(0);
            rCriteria.InitializeSolutionStep(r_model_part, dof_set, A, error, error);
            rCriteria.PostCriteria(r_model_part, dof_set, A, error, error);
            SparseSpaceType::Set(error, 1.0e-6);
            error[ErrorDof] = 0.1;
            return rCriteria.PostCriteria(r_model_part, dof_set, A, error, error);
        };

        for (std::size_t i_dof = 0; i_dof < variables.size(); ++i_dof) {
            for (std::size_t i_tolerance = 0; i_tolerance < rKeys.size(); ++i_tolerance) {
                // Only one of the tolerances is bigger than the error
                std::vector<double> tolerances(rKeys.size());
                Parameters settings(R"({})");
                for (std::size_t i = 0; i < rKeys.size(); ++i) {
                    tolerances[i] = (i == i_tolerance) ? 0.5 : (i % 2 == 0 ? 1.0e-4 : 1.0e-9);
                    settings.AddDouble(rKeys[i], tolerances[i]);
                }
                const bool converged = i_tolerance/2 == blocks[i_dof];
                const auto& t = tolerances;
                typename TCriteria::Pointer p_criteria;
                if constexpr (is_frictional) {
                    p_criteria = Kratos::make_shared<TCriteria>(t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8], t[9], 1.0e-4);
                } else {
                    p_criteria = Kratos::make_shared<TCriteria>(t[0], t[1], t[2], t[3], t[4], t[5]);
                }
                KRATOS_EXPECT_EQ(check_convergence(*p_criteria, i_dof), converged) << "Constructor with values. Error in " << variables[i_dof]->Name() << ", tolerance " << rKeys[i_tolerance] << std::endl;
                TCriteria criteria_settings(settings);
                KRATOS_EXPECT_EQ(check_convergence(criteria_settings, i_dof), converged) << "Constructor with settings. Error in " << variables[i_dof]->Name() << ", tolerance " << rKeys[i_tolerance] << std::endl;
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierContactCriteriaTolerances, KratosContactStructuralMechanicsFastSuite)
{
    TestTolerances<DisplacementLagrangeMultiplierContactCriteria<SparseSpaceType, LocalSpaceType>>({
        "displacement_relative_tolerance", "displacement_absolute_tolerance",
        "rotation_relative_tolerance", "rotation_absolute_tolerance",
        "contact_displacement_relative_tolerance", "contact_displacement_absolute_tolerance"
    });
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierMixedContactCriteriaTolerances, KratosContactStructuralMechanicsFastSuite)
{
    TestTolerances<DisplacementLagrangeMultiplierMixedContactCriteria<SparseSpaceType, LocalSpaceType>>({
        "residual_relative_tolerance", "residual_absolute_tolerance",
        "rotation_residual_relative_tolerance", "rotation_residual_absolute_tolerance",
        "contact_displacement_relative_tolerance", "contact_displacement_absolute_tolerance"
    });
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierResidualContactCriteriaTolerances, KratosContactStructuralMechanicsFastSuite)
{
    TestTolerances<DisplacementLagrangeMultiplierResidualContactCriteria<SparseSpaceType, LocalSpaceType>>({
        "residual_relative_tolerance", "residual_absolute_tolerance",
        "rotation_residual_relative_tolerance", "rotation_residual_absolute_tolerance",
        "contact_residual_relative_tolerance", "contact_residual_absolute_tolerance"
    });
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierFrictionalContactCriteriaTolerances, KratosContactStructuralMechanicsFastSuite)
{
    TestTolerances<DisplacementLagrangeMultiplierFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>({
        "displacement_relative_tolerance", "displacement_absolute_tolerance",
        "rotation_relative_tolerance", "rotation_absolute_tolerance",
        "contact_displacement_relative_tolerance", "contact_displacement_absolute_tolerance",
        "frictional_stick_contact_displacement_relative_tolerance", "frictional_stick_contact_displacement_absolute_tolerance",
        "frictional_slip_contact_displacement_relative_tolerance", "frictional_slip_contact_displacement_absolute_tolerance"
    });
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierMixedFrictionalContactCriteriaTolerances, KratosContactStructuralMechanicsFastSuite)
{
    TestTolerances<DisplacementLagrangeMultiplierMixedFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>({
        "residual_relative_tolerance", "residual_absolute_tolerance",
        "rotation_residual_relative_tolerance", "rotation_residual_absolute_tolerance",
        "contact_displacement_relative_tolerance", "contact_displacement_absolute_tolerance",
        "frictional_stick_contact_displacement_relative_tolerance", "frictional_stick_contact_displacement_absolute_tolerance",
        "frictional_slip_contact_displacement_relative_tolerance", "frictional_slip_contact_displacement_absolute_tolerance"
    });
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierResidualFrictionalContactCriteriaTolerances, KratosContactStructuralMechanicsFastSuite)
{
    TestTolerances<DisplacementLagrangeMultiplierResidualFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>({
        "residual_relative_tolerance", "residual_absolute_tolerance",
        "rotation_residual_relative_tolerance", "rotation_residual_absolute_tolerance",
        "contact_residual_relative_tolerance", "contact_residual_absolute_tolerance",
        "frictional_stick_contact_residual_relative_tolerance", "frictional_stick_contact_residual_absolute_tolerance",
        "frictional_slip_contact_residual_relative_tolerance", "frictional_slip_contact_residual_absolute_tolerance"
    });
}

/**
* Checks that ensure_contact only throws an error if there are not active nodes, and not if the residual is zero because the problem is already solved, or if the multiplier is too small
*/
template<class TCriteria>
void TestEnsureContact()
{
    for (const bool active : {true, false}) {
        Model this_model;
        ModelPart& r_model_part = this_model.CreateModelPart("Main", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
        r_model_part.AddNodalSolutionStepVariable(NORMAL);

        auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
        p_node->FastGetSolutionStepValue(NORMAL_X) = 1.0;
        p_node->SetValue(FRICTION_COEFFICIENT, 0.5);
        p_node->Set(SLAVE, true);
        p_node->Set(ACTIVE, active);

        const std::vector<const Variable<double>*> variables = {&DISPLACEMENT_X, &VECTOR_LAGRANGE_MULTIPLIER_X, &VECTOR_LAGRANGE_MULTIPLIER_Y};
        ModelPart::DofsArrayType dof_set;
        for (std::size_t i = 0; i < variables.size(); ++i) {
            auto p_dof = p_node->pAddDof(*variables[i]);
            p_dof->SetEquationId(i);
            dof_set.push_back(p_dof);
        }
        dof_set.Sort();

        SparseSpaceType::MatrixType A(3, 3);
        SparseSpaceType::VectorType Dx(3), b(3);
        SparseSpaceType::SetToZero(Dx);
        SparseSpaceType::SetToZero(b);
        TCriteria criteria(Parameters(R"({"ensure_contact" : true})"));
        criteria.SetEchoLevel(0);
        criteria.InitializeSolutionStep(r_model_part, dof_set, A, Dx, b);
        if (active) {
            KRATOS_EXPECT_TRUE(criteria.PostCriteria(r_model_part, dof_set, A, Dx, b));
        } else {
            KRATOS_EXPECT_EXCEPTION_IS_THROWN(criteria.PostCriteria(r_model_part, dof_set, A, Dx, b), "CONTACT LOST");
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierContactCriteriaEnsureContact, KratosContactStructuralMechanicsFastSuite)
{
    TestEnsureContact<DisplacementLagrangeMultiplierContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierMixedContactCriteriaEnsureContact, KratosContactStructuralMechanicsFastSuite)
{
    TestEnsureContact<DisplacementLagrangeMultiplierMixedContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierFrictionalContactCriteriaEnsureContact, KratosContactStructuralMechanicsFastSuite)
{
    TestEnsureContact<DisplacementLagrangeMultiplierFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierMixedFrictionalContactCriteriaEnsureContact, KratosContactStructuralMechanicsFastSuite)
{
    TestEnsureContact<DisplacementLagrangeMultiplierMixedFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierResidualContactCriteriaEnsureContact, KratosContactStructuralMechanicsFastSuite)
{
    TestEnsureContact<DisplacementLagrangeMultiplierResidualContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

KRATOS_TEST_CASE_IN_SUITE(DisplacementLagrangeMultiplierResidualFrictionalContactCriteriaEnsureContact, KratosContactStructuralMechanicsFastSuite)
{
    TestEnsureContact<DisplacementLagrangeMultiplierResidualFrictionalContactCriteria<SparseSpaceType, LocalSpaceType>>();
}

} // namespace Kratos::Testing
