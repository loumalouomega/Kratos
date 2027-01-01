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
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_frictional_contact_criteria.h"
#include "custom_strategies/custom_convergencecriterias/displacement_lagrangemultiplier_mixed_frictional_contact_criteria.h"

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

} // namespace Kratos::Testing
