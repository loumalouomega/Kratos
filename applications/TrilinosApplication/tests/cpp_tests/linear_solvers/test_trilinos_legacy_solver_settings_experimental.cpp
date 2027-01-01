//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// Project includes
#include "testing/testing.h"
#include "custom_utilities/trilinos_legacy_solver_settings.h"
#include "tests/cpp_tests/trilinos_fast_suite.h"

namespace Kratos::Testing
{

namespace
{

void CheckTranslation(const std::string& rLegacySettings, const std::string& rExpectedSettings)
{
    Parameters legacy_settings(rLegacySettings);
    Parameters original_settings = legacy_settings.Clone();
    Parameters expected_settings(rExpectedSettings);
    Parameters settings = TrilinosLegacySolverSettings::Translate(legacy_settings);
    KRATOS_EXPECT_TRUE(settings.IsEquivalentTo(expected_settings));
    KRATOS_EXPECT_TRUE(legacy_settings.IsEquivalentTo(original_settings));
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(TrilinosLegacySolverSettingsAztec, KratosTrilinosApplicationMPITestSuite)
{
    CheckTranslation(R"({
        "solver_type"                            : "aztec",
        "tolerance"                              : 1.0e-5,
        "preconditioner_type"                    : "ILU0",
        "overlap_level"                          : 1,
        "scaling"                                : true,
        "trilinos_aztec_parameter_list"          : {"AZ_solver" : "AZ_bicgstab", "AZ_kspace" : 30, "AZ_output" : "AZ_none", "AZ_conv" : "AZ_rhs"},
        "trilinos_preconditioner_parameter_list" : {"fact: level-of-fill" : 2}
    })", R"({
        "solver_type"                  : "bicgstab",
        "tolerance"                    : 1.0e-5,
        "max_iteration"                : 200,
        "preconditioner_type"          : "ilu0",
        "gmres_krylov_space_dimension" : 30,
        "verbosity"                    : 0
    })");

    // The default solver of Aztec
    CheckTranslation(R"({"solver_type" : "aztec"})", R"({
        "solver_type"         : "gmres",
        "tolerance"           : 1.0e-6,
        "max_iteration"       : 200,
        "preconditioner_type" : "none"
    })");

    // The names that are shared with Belos are only translated if there are settings of Aztec
    CheckTranslation(R"({"solver_type" : "cg", "scaling" : false})", R"({
        "solver_type"         : "cg",
        "tolerance"           : 1.0e-6,
        "max_iteration"       : 200,
        "preconditioner_type" : "none"
    })");
    CheckTranslation(R"({"solver_type" : "cg", "preconditioner_type" : "ilu0"})", R"({"solver_type" : "cg", "preconditioner_type" : "ilu0"})");
}

KRATOS_TEST_CASE_IN_SUITE(TrilinosLegacySolverSettingsAmesos, KratosTrilinosApplicationMPITestSuite)
{
    CheckTranslation(R"({"solver_type" : "amesos"})", R"({"solver_type" : "klu2"})");
    CheckTranslation(R"({"solver_type" : "klu"})", R"({"solver_type" : "klu2"})");
    CheckTranslation(R"({"solver_type" : "super_lu_dist"})", R"({"solver_type" : "super_lu_dist2"})");
    CheckTranslation(R"({
        "solver_type"                    : "amesos",
        "amesos_solver_type"             : "Amesos_Mumps",
        "trilinos_amesos_parameter_list" : {"PrintTiming" : true}
    })", R"({"solver_type" : "mumps2"})");

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        TrilinosLegacySolverSettings::Translate(Parameters(R"({"solver_type" : "amesos", "amesos_solver_type" : "Amesos_Lapack"})")),
        "The Amesos solver \"Amesos_Lapack\" has no equivalent for Tpetra");
}

KRATOS_TEST_CASE_IN_SUITE(TrilinosLegacySolverSettingsML, KratosTrilinosApplicationMPITestSuite)
{
    // The defaults are the ones of the ML solver, not the ones of the MueLu solver
    CheckTranslation(R"({"solver_type" : "multi_level"})", R"({
        "solver_type"      : "multi_level",
        "symmetric"        : false,
        "krylov_type"      : "gmres",
        "tolerance"        : 1.0e-6,
        "max_iteration"    : 200,
        "muelu_parameters" : {}
    })");

    CheckTranslation(R"({
        "solver_type"                        : "multi_level",
        "symmetric"                          : true,
        "max_levels"                         : 4,
        "scaling"                            : false,
        "reform_preconditioner_at_each_step" : false,
        "trilinos_aztec_parameter_list"      : {"AZ_solver" : "AZ_cg"},
        "trilinos_ml_parameter_list"         : {"coarse: max size" : 100, "aggregation: type" : "Uncoupled"}
    })", R"({
        "solver_type"      : "multi_level",
        "symmetric"        : true,
        "krylov_type"      : "cg",
        "tolerance"        : 1.0e-6,
        "max_iteration"    : 200,
        "muelu_parameters" : {"max levels" : 4, "coarse: max size" : 100}
    })");
}

KRATOS_TEST_CASE_IN_SUITE(TrilinosLegacySolverSettingsNotLegacy, KratosTrilinosApplicationMPITestSuite)
{
    for (const std::string settings : {R"({"solver_type" : "amgcl", "scaling" : false})", R"({"solver_type" : "muelu", "symmetric" : true})", R"({"solver_type" : "amesos2"})"}) {
        CheckTranslation(settings, settings);
    }
}

} // namespace Kratos::Testing
