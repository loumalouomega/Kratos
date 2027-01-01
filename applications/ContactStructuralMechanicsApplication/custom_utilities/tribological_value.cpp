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

// External includes

// Project includes
#include "includes/kratos_components.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_utilities/tribological_value.h"

namespace Kratos
{

namespace
{
/**
 * @brief This method tells if a variable is the history of the friction, which is stored in the slave nodes and it is zero until they slide
 */
bool IsHistoryVariable(const Variable<double>& rVariable)
{
    return rVariable == ACCUMULATED_SLIP || rVariable == FRICTIONAL_WORK || rVariable == WEAR_DEPTH;
}

/**
 * @brief This method tells if a node has the value of a variable
 */
bool HasNodalValue(
    const Variable<double>& rVariable,
    const Node& rNode
    )
{
    return rNode.SolutionStepsDataHas(rVariable) || rNode.Has(rVariable) || IsHistoryVariable(rVariable);
}

/**
 * @brief This method returns the value of a variable in a node
 */
double GetNodalValue(
    const Variable<double>& rVariable,
    const Node& rNode
    )
{
    KRATOS_ERROR_IF_NOT(HasNodalValue(rVariable, rNode)) << "The friction depends on " << rVariable.Name() << ", which is not defined in the node " << rNode.Id() << std::endl;
    if (rNode.SolutionStepsDataHas(rVariable)) return rNode.FastGetSolutionStepValue(rVariable);
    return rNode.Has(rVariable) ? rNode.GetValue(rVariable) : 0.0;
}
} // namespace

/***********************************************************************************/
/***********************************************************************************/

TribologicalValue::TribologicalValue(const Parameters& rSettings)
{
    AddFactor(rSettings);
}

/***********************************************************************************/
/***********************************************************************************/

TribologicalValue::TribologicalValue(const TribologicalValue& rOther)
    : mConstant(rOther.mConstant),
      mFactors(rOther.mFactors)
{
    for (auto& r_factor : mFactors) {
        if (r_factor.pFunction != nullptr) r_factor.pFunction = r_factor.pFunction->Clone();
    }
}

/***********************************************************************************/
/***********************************************************************************/

void TribologicalValue::AddFactor(const Parameters& rSettings)
{
    KRATOS_TRY;

    if (rSettings.IsNumber()) {
        mConstant *= rSettings.GetDouble();
        return;
    }

    Factor factor;
    if (rSettings.IsString()) {
        factor.pFunction = Kratos::make_shared<BasicGenericFunctionUtility>(rSettings.GetString());
        mFactors.push_back(factor);
        return;
    }

    const std::string message = "A tribological parameter must be a number, a function, or an object with \"value\" and \"factors\", \"function\" or \"variable\". Given: ";
    KRATOS_ERROR_IF_NOT(rSettings.IsSubParameter()) << message << rSettings.PrettyPrintJsonString() << std::endl;
    const bool is_product = rSettings.Has("value") || rSettings.Has("factors");
    const bool is_function = rSettings.Has("function");
    const bool is_variable = rSettings.Has("variable");
    KRATOS_ERROR_IF(static_cast<int>(is_product) + static_cast<int>(is_function) + static_cast<int>(is_variable) != 1) << message << rSettings.PrettyPrintJsonString() << std::endl;
    const std::vector<std::string> valid_names = is_product ? std::vector<std::string>{"value", "factors"} : is_function ? std::vector<std::string>{"function", "attached_to"} : std::vector<std::string>{"variable", "data", "attached_to"};
    for (auto it_setting = rSettings.begin(); it_setting != rSettings.end(); ++it_setting) {
        KRATOS_ERROR_IF(std::find(valid_names.begin(), valid_names.end(), it_setting.name()) == valid_names.end()) << "\"" << it_setting.name() << "\" is not valid in " << rSettings.PrettyPrintJsonString() << std::endl;
    }

    if (is_product) {
        if (rSettings.Has("value")) AddFactor(rSettings["value"]);
        if (rSettings.Has("factors")) {
            for (const auto& r_factor_settings : rSettings["factors"]) AddFactor(r_factor_settings);
        }
        return;
    }

    if (rSettings.Has("attached_to")) factor.AttachedTo = rSettings["attached_to"].GetString();
    if (is_function) {
        factor.pFunction = Kratos::make_shared<BasicGenericFunctionUtility>(rSettings["function"].GetString());
    } else {
        const std::string variable_name = rSettings["variable"].GetString();
        KRATOS_ERROR_IF_NOT(KratosComponents<Variable<double>>::Has(variable_name)) << "\"" << variable_name << "\" is not a variable with a scalar value" << std::endl;
        factor.pVariable = &KratosComponents<Variable<double>>::Get(variable_name);
        KRATOS_ERROR_IF(factor.AttachedTo != "" && IsHistoryVariable(*factor.pVariable)) << variable_name << " is stored in the slave nodes, so it cannot be attached to \"" << factor.AttachedTo << "\"" << std::endl;
        if (rSettings.Has("data")) {
            const Matrix data = rSettings["data"].GetMatrix();
            KRATOS_ERROR_IF(data.size1() == 0 || data.size2() != 2) << "The data of a table are pairs of values. Given: " << rSettings["data"].PrettyPrintJsonString() << std::endl;
            for (std::size_t i = 0; i < data.size1(); ++i) {
                KRATOS_ERROR_IF(i > 0 && data(i, 0) <= data(i - 1, 0)) << "The arguments of a table must be increasing. Given: " << rSettings["data"].PrettyPrintJsonString() << std::endl;
                factor.Data.PushBack(data(i, 0), data(i, 1));
            }
        }
    }
    mFactors.push_back(factor);

    KRATOS_CATCH("");
}

/***********************************************************************************/
/***********************************************************************************/

bool TribologicalValue::IsConstant() const
{
    return mFactors.empty();
}

/***********************************************************************************/
/***********************************************************************************/

bool TribologicalValue::IsAttached() const
{
    return std::any_of(mFactors.begin(), mFactors.end(), [](const Factor& rFactor) {return rFactor.AttachedTo != "";});
}

/***********************************************************************************/
/***********************************************************************************/

double TribologicalValue::Evaluate(
    const Location& rSlave,
    const Location& rMaster,
    const double Time
    ) const
{
    const bool is_initial = rMaster.pSurface == nullptr;
    double value = mConstant;
    for (const auto& r_factor : mFactors) {
        // The surface where it is evaluated
        const Location* p_location = &rSlave;
        if (r_factor.AttachedTo != "") {
            const auto is_attached = [&r_factor](const Surface& rSurface) {return rSurface.Material == r_factor.AttachedTo || rSurface.State == r_factor.AttachedTo;};
            const bool is_slave = is_attached(*rSlave.pSurface);
            if (is_initial) {
                if (!is_slave) continue;
            } else {
                const bool is_master = is_attached(*rMaster.pSurface);
                KRATOS_ERROR_IF(is_slave == is_master) << "A tribological parameter is attached to \"" << r_factor.AttachedTo << "\", which must be the material or the state of one, and only one, of the surfaces. They are: \"" << rSlave.pSurface->Material << "\" (\"" << rSlave.pSurface->State << "\") and \"" << rMaster.pSurface->Material << "\" (\"" << rMaster.pSurface->State << "\")" << std::endl;
                if (is_master) p_location = &rMaster;
            }
        }

        if (r_factor.pFunction != nullptr) {
            array_1d<double, 3> coordinates = ZeroVector(3), initial_coordinates = ZeroVector(3);
            for (const auto& r_node_weight : p_location->NodesWeights) {
                noalias(coordinates) += r_node_weight.second * r_node_weight.first->Coordinates();
                noalias(initial_coordinates) += r_node_weight.second * r_node_weight.first->GetInitialPosition().Coordinates();
            }
            value *= r_factor.pFunction->CallFunction(coordinates[0], coordinates[1], coordinates[2], Time, initial_coordinates[0], initial_coordinates[1], initial_coordinates[2]);
        } else {
            if (is_initial && !HasNodalValue(*r_factor.pVariable, *p_location->NodesWeights[0].first)) continue;
            double variable_value = 0.0;
            for (const auto& r_node_weight : p_location->NodesWeights) {
                variable_value += r_node_weight.second * GetNodalValue(*r_factor.pVariable, *r_node_weight.first);
            }
            const auto& r_data = r_factor.Data.Data();
            value *= r_data.empty() ? variable_value : r_factor.Data.GetValue(std::clamp(variable_value, r_data.front().first, r_data.back().first)); // NOTE: Out of its range the table extrapolates
        }
    }
    return value;
}

}  // namespace Kratos.
