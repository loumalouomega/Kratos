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
#include "custom_strategies/custom_convergencecriterias/displacement_residual_contact_criteria.h"

namespace Kratos::Testing
{

/**
* Checks that the residual of the DoFs with constraints, which contains the reactions of the constraints, is not considered
*/
KRATOS_TEST_CASE_IN_SUITE(DisplacementResidualContactCriteriaConstraints, KratosContactStructuralMechanicsFastSuite)
{
    using SparseSpaceType = TDefaultSparseSpace<double>;
    using LocalSpaceType = TDefaultDenseSpace<double>;

    for (const bool add_constraint : {false, true}) {
        Model this_model;
        ModelPart& r_model_part = this_model.CreateModelPart("Main", 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

        // One DoF for each node
        ModelPart::DofsArrayType dof_set;
        for (std::size_t i = 0; i < 3; ++i) {
            auto p_node = r_model_part.CreateNewNode(i + 1, static_cast<double>(i), 0.0, 0.0);
            auto p_dof = p_node->pAddDof(DISPLACEMENT_X);
            p_dof->SetEquationId(i);
            dof_set.push_back(p_dof);
        }
        dof_set.Sort();

        if (add_constraint) {
            r_model_part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 1, r_model_part.GetNode(1), DISPLACEMENT_X, r_model_part.GetNode(2), DISPLACEMENT_X, 1.0, 0.0);
        }

        SparseSpaceType::MatrixType A(3, 3);
        SparseSpaceType::VectorType Dx(3), b(3);
        SparseSpaceType::SetToZero(Dx);
        DisplacementResidualContactCriteria<SparseSpaceType, LocalSpaceType> criteria(1.0e-4, 1.0e-9, 1.0e-4, 1.0e-9);
        criteria.SetEchoLevel(0);
        criteria.InitializeSolutionStep(r_model_part, dof_set, A, Dx, b);

        // The first residual is the reference
        b[0] = 1.0; b[1] = -1.0; b[2] = 1.0;
        KRATOS_EXPECT_FALSE(criteria.PostCriteria(r_model_part, dof_set, A, Dx, b));

        // Only the reactions of the constraint remain
        b[2] = 0.0;
        KRATOS_EXPECT_EQ(criteria.PostCriteria(r_model_part, dof_set, A, Dx, b), add_constraint);

        // The DoF without constraints must be still considered
        b[2] = 0.5;
        KRATOS_EXPECT_FALSE(criteria.PostCriteria(r_model_part, dof_set, A, Dx, b));
    }
}

} // namespace Kratos::Testing
