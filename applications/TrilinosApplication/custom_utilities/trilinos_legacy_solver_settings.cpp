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

// System includes
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/kratos_components.h"
#include "input_output/logger.h"
#include "custom_utilities/trilinos_legacy_solver_settings.h"

namespace Kratos::TrilinosLegacySolverSettings
{

namespace
{

using NameMapType = std::unordered_map<std::string, std::string>;

const NameMapType AztecToKratosSolverNames = {
    {"AZ_cg",             "cg"},
    {"AZ_cg_condnum",     "cg"},
    {"AZ_gmres",          "gmres"},
    {"AZ_gmres_condnum",  "gmres"},
    {"AZ_bicgstab",       "bicgstab"}
};

// The preconditioners of the Aztec solver. There is no incomplete Cholesky nor direct solver in the Belos wrapper, hence the closest one is used
const NameMapType AztecToBelosPreconditioners = {
    {"none",                   "none"},
    {"None",                   "none"},
    {"diagonal",               "diagonal"},
    {"DiagonalPreconditioner", "diagonal"},
    {"ilu0",                   "ilu0"},
    {"ILU0",                   "ilu0"},
    {"icc",                    "ilu0"},
    {"ICC",                    "ilu0"},
    {"ilut",                   "ilut"},
    {"ILUT",                   "ilut"},
    {"amesos",                 "ilut"},
    {"AmesosPreconditioner",   "ilut"}
};

const NameMapType AmesosToAmesos2Solvers = {
    {"klu",                "klu2"},
    {"Amesos_Klu",         "klu2"},
    {"super_lu_dist",      "super_lu_dist2"},
    {"Amesos_Superludist", "super_lu_dist2"},
    {"mumps",              "mumps2"},
    {"Amesos_Mumps",       "mumps2"}
};

// The entries of the ML parameter list that have the same meaning in MueLu
const NameMapType MLToMueLuParameters = {
    {"max levels",       "max levels"},
    {"coarse: max size", "coarse: max size"},
    {"PDE equations",    "number of equations"}
};

/// Sets a value, if it was not already defined
template<class TValueType>
void SetDefault(Parameters Settings, const std::string& rName, const TValueType& rValue)
{
    if (!Settings.Has(rName)) {
        Settings.AddEmptyValue(rName);
        Settings[rName].Set(rValue);
    }
}

/// Sets a value, whether it was already defined or not
template<class TValueType>
void SetValue(Parameters Settings, const std::string& rName, const TValueType& rValue)
{
    if (Settings.Has(rName)) {
        Settings.RemoveValue(rName);
    }
    SetDefault(Settings, rName, rValue);
}

/// Removes a flag that has no equivalent. It is only reported if it is not the value that describes what the new solver does
void RemoveFlag(Parameters Settings, const std::string& rName, const bool NewSolverBehaviour, std::vector<std::string>& rIgnored)
{
    if (Settings.Has(rName)) {
        if (Settings[rName].GetBool() != NewSolverBehaviour) {
            rIgnored.push_back(rName);
        }
        Settings.RemoveValue(rName);
    }
}

/// Removes a parameter list in the format of the old Trilinos packages, reporting all of its entries
void RemoveParameterList(Parameters Settings, const std::string& rName, std::vector<std::string>& rIgnored)
{
    if (Settings.Has(rName)) {
        const Parameters list = Settings[rName];
        for (auto it = list.begin(); it != list.end(); ++it) {
            rIgnored.push_back(rName + "/" + it.name());
        }
        Settings.RemoveValue(rName);
    }
}

/// Translates the entries of the Aztec parameter list that have an equivalent
void TranslateAztecParameterList(Parameters Settings, const std::string& rSolverNameSetting, std::vector<std::string>& rIgnored)
{
    const std::string name = "trilinos_aztec_parameter_list";
    if (Settings.Has(name)) {
        Parameters list = Settings[name];

        if (list.Has("AZ_solver") && list["AZ_solver"].IsString()) {
            const auto it_solver = AztecToKratosSolverNames.find(list["AZ_solver"].GetString());
            if (it_solver != AztecToKratosSolverNames.end()) {
                SetValue(Settings, rSolverNameSetting, it_solver->second);
                list.RemoveValue("AZ_solver");
            }
        }
        if (list.Has("AZ_kspace") && list["AZ_kspace"].IsInt()) {
            SetValue(Settings, "gmres_krylov_space_dimension", list["AZ_kspace"].GetInt());
            list.RemoveValue("AZ_kspace");
        }
        if (list.Has("AZ_output")) {
            const Parameters output = list["AZ_output"];
            SetValue(Settings, "verbosity", output.IsInt() ? output.GetInt() : static_cast<int>(output.GetString() != "AZ_none"));
            list.RemoveValue("AZ_output");
        }

        RemoveParameterList(Settings, name, rIgnored);
    }
}

void TranslateAztec(Parameters Settings, std::vector<std::string>& rIgnored)
{
    if (Settings["solver_type"].GetString() == "aztec") {
        Settings["solver_type"].SetString("gmres"); // The default one of Aztec
    }
    TranslateAztecParameterList(Settings, "solver_type", rIgnored);

    SetDefault(Settings, "tolerance", 1.0e-6);
    SetDefault(Settings, "max_iteration", 200);
    SetDefault(Settings, "preconditioner_type", std::string("none"));

    const std::string preconditioner_type = Settings["preconditioner_type"].GetString();
    const auto it_preconditioner = AztecToBelosPreconditioners.find(preconditioner_type);
    if (it_preconditioner != AztecToBelosPreconditioners.end()) {
        Settings["preconditioner_type"].SetString(it_preconditioner->second);
    }

    RemoveFlag(Settings, "scaling", false, rIgnored);
    if (Settings.Has("overlap_level")) {
        if (Settings["overlap_level"].GetInt() != 0 && Settings["preconditioner_type"].GetString() != "none") {
            rIgnored.push_back("overlap_level");
        }
        Settings.RemoveValue("overlap_level");
    }
    RemoveParameterList(Settings, "trilinos_preconditioner_parameter_list", rIgnored);
}

void TranslateAmesos(Parameters Settings, std::vector<std::string>& rIgnored)
{
    std::string solver_type = Settings["solver_type"].GetString();
    if (solver_type == "amesos") {
        solver_type = Settings.Has("amesos_solver_type") ? Settings["amesos_solver_type"].GetString() : "Amesos_Klu";
    }

    const auto it_solver = AmesosToAmesos2Solvers.find(solver_type);
    KRATOS_ERROR_IF(it_solver == AmesosToAmesos2Solvers.end()) << "The Amesos solver \"" << solver_type
        << "\" has no equivalent for Tpetra. Please use \"solver_type\" : \"amesos2\", and select the solver with \"amesos2_solver_type\"" << std::endl;
    Settings["solver_type"].SetString(it_solver->second);

    if (Settings.Has("amesos_solver_type")) {
        Settings.RemoveValue("amesos_solver_type");
    }
    RemoveParameterList(Settings, "trilinos_amesos_parameter_list", rIgnored);
}

void TranslateML(Parameters Settings, std::vector<std::string>& rIgnored)
{
    // The defaults of the ML solver, which are for non-symmetric matrices
    SetDefault(Settings, "symmetric", false);
    SetDefault(Settings, "tolerance", 1.0e-6);
    SetDefault(Settings, "max_iteration", 200);
    SetDefault(Settings, "krylov_type", std::string(Settings["symmetric"].GetBool() ? "bicgstab" : "gmres"));
    TranslateAztecParameterList(Settings, "krylov_type", rIgnored);

    if (!Settings.Has("muelu_parameters")) {
        Settings.AddValue("muelu_parameters", Parameters(R"({})"));
    }
    Parameters muelu_parameters = Settings["muelu_parameters"];

    if (Settings.Has("trilinos_ml_parameter_list")) {
        Parameters list = Settings["trilinos_ml_parameter_list"];
        for (const auto& [r_ml_name, r_muelu_name] : MLToMueLuParameters) {
            if (list.Has(r_ml_name) && list[r_ml_name].IsInt()) {
                SetDefault(muelu_parameters, r_muelu_name, list[r_ml_name].GetInt());
                list.RemoveValue(r_ml_name);
            }
        }
        if (list.Has("ML output") && list["ML output"].IsInt()) {
            SetDefault(Settings, "verbosity", list["ML output"].GetInt());
            list.RemoveValue("ML output");
        }
        RemoveParameterList(Settings, "trilinos_ml_parameter_list", rIgnored);
    }
    if (Settings.Has("max_levels")) {
        SetDefault(muelu_parameters, "max levels", Settings["max_levels"].GetInt());
        Settings.RemoveValue("max_levels");
    }

    RemoveFlag(Settings, "scaling", false, rIgnored);
    RemoveFlag(Settings, "reform_preconditioner_at_each_step", true, rIgnored);
}

/// Checks if any of the settings that only exist for the old solvers is used
bool HasAnyOf(const Parameters Settings, const std::vector<std::string>& rNames)
{
    for (const auto& r_name : rNames) {
        if (Settings.Has(r_name)) {
            return true;
        }
    }
    return false;
}

} // anonymous namespace

Parameters Translate(Parameters Settings)
{
    const std::string solver_type = Settings["solver_type"].GetString();

    Parameters translated_settings = Settings.Clone();
    std::vector<std::string> ignored;
    bool is_deprecated = true;

    if (solver_type == "aztec") {
        TranslateAztec(translated_settings, ignored);
    } else if (solver_type == "cg" || solver_type == "gmres" || solver_type == "bicgstab") {
        // These names are also the ones of the Belos solvers
        const std::string preconditioner_type = Settings.Has("preconditioner_type") ? Settings["preconditioner_type"].GetString() : "none";
        const auto it_preconditioner = AztecToBelosPreconditioners.find(preconditioner_type);
        const bool is_aztec_preconditioner = it_preconditioner != AztecToBelosPreconditioners.end() && it_preconditioner->second != preconditioner_type;
        if (!is_aztec_preconditioner && !HasAnyOf(Settings, {"overlap_level", "scaling", "trilinos_aztec_parameter_list", "trilinos_preconditioner_parameter_list"})) {
            return Settings;
        }
        TranslateAztec(translated_settings, ignored);
    } else if (solver_type == "amesos" || solver_type == "klu" || solver_type == "super_lu_dist" || solver_type == "mumps") {
        TranslateAmesos(translated_settings, ignored);
    } else if (solver_type == "multi_level") {
        // This name is kept for the MueLu solver
        is_deprecated = HasAnyOf(Settings, {"max_levels", "scaling", "reform_preconditioner_at_each_step", "trilinos_aztec_parameter_list", "trilinos_ml_parameter_list"});
        TranslateML(translated_settings, ignored);
    } else {
        return Settings;
    }

    if (is_deprecated) {
        std::stringstream message;
        message << "The settings of the linear solver \"" << solver_type << "\" are the ones of a Trilinos package that only works with Epetra. "
            << "They are deprecated, the equivalent ones for Tpetra are:\n" << translated_settings.PrettyPrintJsonString();
        if (!ignored.empty()) {
            message << "\nThe following settings are ignored, as they have no equivalent:";
            for (const auto& r_name : ignored) {
                message << "\n    " << r_name;
            }
        }
        KRATOS_WARNING("TrilinosLinearSolverFactory") << message.str() << std::endl;
    }

    return translated_settings;
}

} // namespace Kratos::TrilinosLegacySolverSettings
