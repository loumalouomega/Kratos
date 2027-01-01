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

#pragma once

// System includes
#include <unordered_map>

// External includes

// Project includes
#include "solving_strategies/convergencecriterias/convergence_criteria.h"
#include "utilities/color_utilities.h"
#include "utilities/variable_utils.h"
#include "custom_utilities/contact_utilities.h"
#include "processes/simple_mortar_mapper_wrapper_process.h"

namespace Kratos
{
///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/**
 * @class MPCContactCriteria
 * @ingroup ContactStructuralMechanicsApplication
 * @brief Custom convergence criteria for the contact problem
 * @author Vicente Mataix Ferrandiz
 */
template<class TSparseSpace, class TDenseSpace>
class MPCContactCriteria
    : public  ConvergenceCriteria< TSparseSpace, TDenseSpace >
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of MPCContactCriteria
    KRATOS_CLASS_POINTER_DEFINITION( MPCContactCriteria );

    /// The base class definition
    using BaseType = ConvergenceCriteria<TSparseSpace, TDenseSpace>;

    /// The definition of the current class
    using ClassType = MPCContactCriteria<TSparseSpace, TDenseSpace>;

    /// The dofs array type
    using DofsArrayType = typename BaseType::DofsArrayType;

    /// The sparse matrix type
    using TSystemMatrixType = typename BaseType::TSystemMatrixType;

    /// The dense vector type
    using TSystemVectorType = typename BaseType::TSystemVectorType;

    /// The table stream definition TODO: Replace by logger
    using TablePrinterPointerType = TableStreamUtility::Pointer;

    /// The index type definition
    using IndexType = std::size_t;

    // Geometry definition
    using CouplingGeometryType = CouplingGeometry<Node>;
    
    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor.
     */
    explicit MPCContactCriteria()
        : BaseType()
    {
    }

    /**
     * @brief Default constructor. (with parameters)
     * @param ThisParameters The configuration parameters
     */
    explicit MPCContactCriteria(Kratos::Parameters ThisParameters)
        : BaseType()
    {
        // Validate and assign defaults
        ThisParameters = this->ValidateAndAssignParameters(ThisParameters, this->GetDefaultParameters());
        this->AssignSettings(ThisParameters);
    }

    ///Copy constructor
    MPCContactCriteria( MPCContactCriteria const& rOther )
      : BaseType(rOther)
    {
    }

    /// Destructor
    ~MPCContactCriteria() override = default;

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Create method
     * @param ThisParameters The configuration parameters
     */
    typename BaseType::Pointer Create(Parameters ThisParameters) const override
    {
        return Kratos::make_shared<ClassType>(ThisParameters);
    }

    /**
     * @brief Criterias that need to be called before getting the solution
     * @param rModelPart Reference to the ModelPart containing the contact problem.
     * @param rDofSet Reference to the container of the problem's degrees of freedom (stored by the BuilderAndSolver)
     * @param rA System matrix (unused)
     * @param rDx Vector of results (variations on nodal variables)
     * @param rb RHS vector (residual)
     * @return true if convergence is achieved, false otherwise
     */
    bool PreCriteria(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb
        ) override
    {
        BaseType::PreCriteria(rModelPart, rDofSet, rA, rDx, rb);

        // Auxiliary zero array
        const array_1d<double, 3> zero_array = ZeroVector(3);

        // We initailize the contact force
        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();

        // We save the current WEIGHTED_GAP in the buffer and reset the CONTACT_FORCE
        block_for_each(r_nodes_array, [&](Node& rNode) {
            rNode.SetValue(CONTACT_FORCE, zero_array);
            rNode.FastGetSolutionStepValue(WEIGHTED_GAP, 1) = rNode.FastGetSolutionStepValue(WEIGHTED_GAP);
        });

        // Compute weighted gap
        ComputeWeightedGap(rModelPart);

        // Reset the NODAL_AREA
        VariableUtils().SetNonHistoricalVariableToZero(NODAL_AREA, r_nodes_array);

        return true;
    }

    /**
     * @brief Compute relative and absolute error.
     * @param rModelPart Reference to the ModelPart containing the contact problem.
     * @param rDofSet Reference to the container of the problem's degrees of freedom (stored by the BuilderAndSolver)
     * @param rA System matrix (unused)
     * @param rDx Vector of results (variations on nodal variables)
     * @param rb RHS vector (residual)
     * @return true if convergence is achieved, false otherwise
     */
    bool PostCriteria(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        const TSystemMatrixType& rA,
        const TSystemVectorType& rDx,
        const TSystemVectorType& rb
        ) override
    {
        // We call the base class
        BaseType::PostCriteria(rModelPart, rDofSet, rA, rDx, rb);

        // Getting process info
        const ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
        if (r_process_info[NL_ITERATION_NUMBER] > 0) {
            // Getting REACTION_CHECK_STIFFNESS_FACTOR
            const double reaction_check_stiffness_factor = r_process_info.Has(REACTION_CHECK_STIFFNESS_FACTOR) ?  r_process_info.GetValue(REACTION_CHECK_STIFFNESS_FACTOR) : 1.0e-12;

            // Compute weighted gap
            ComputeWeightedGap(rModelPart);

            // Transfer reaction from master to slave
            std::size_t sub_contact_counter = 0;
            CounterContactModelParts(rModelPart, sub_contact_counter);

            // Mapping reaction
            Parameters mapping_parameters = Parameters(R"({"distance_threshold" : 1.0e24, "update_interface" : false, "origin_variable" : "REACTION", "mapping_coefficient" : -1.0e0})" );
            if (r_process_info.Has(DISTANCE_THRESHOLD)) {
                mapping_parameters["distance_threshold"].SetDouble(r_process_info[DISTANCE_THRESHOLD]);
            }
            auto& r_contact_model_part = rModelPart.GetSubModelPart("Contact");
            for (std::size_t i_contact = 0; i_contact < sub_contact_counter; ++i_contact) {
                auto& r_sub = r_contact_model_part.GetSubModelPart("ContactSub" + std::to_string(i_contact));
                auto& r_sub_master = r_sub.GetSubModelPart("MasterSubModelPart" + std::to_string(i_contact));
                auto& r_sub_slave = r_sub.GetSubModelPart("SlaveSubModelPart" + std::to_string(i_contact));
                SimpleMortarMapperProcessWrapper(r_sub_master, r_sub_slave, mapping_parameters).Execute();
            }

            // TODO: Add frictional check

            // Getting process info
            Properties::Pointer p_properties = rModelPart.Elements().begin()->pGetProperties();
            for (auto& r_elements : rModelPart.Elements()) {
                if (r_elements.pGetProperties()->Has(YOUNG_MODULUS)) {
                    p_properties = r_elements.pGetProperties();
                }
            }

            // Defining the convergence
            IndexType is_active_set_converged = 0, is_slip_converged = 0;

            // Checking just after first iteration
            // We get the YOUNG_MODULUS
            const double young_modulus = p_properties->Has(YOUNG_MODULUS) ? p_properties->GetValue(YOUNG_MODULUS) : 0.0;
            const double auxiliary_check = young_modulus > 0.0 ? -(reaction_check_stiffness_factor * young_modulus) : 0.0;

            // The gap of the closed nodes is only numerical error, so its sign cannot be used. The limit is relative to the size of the elements
            const double gap_tolerance_factor = 1.0e-9;
            const bool is_mesh_tying = rModelPart.IsNot(SLIP) && rModelPart.Is(RIGID);

            // We check the active/inactive set during the first non-linear iteration or for the general semi-smooth case
            auto& r_nodes_array = r_contact_model_part.Nodes();

            // If frictionaless or mesh tying
            if (rModelPart.IsNot(SLIP)) {
                is_active_set_converged = block_for_each<SumReduction<IndexType>>(r_nodes_array, [&](Node& rNode) {
                    if (rNode.Is(SLAVE)) {
                        // The contact force corresponds with the reaction in the normal direction
                        const array_1d<double, 3>& r_total_force = rNode.FastGetSolutionStepValue(REACTION);

                        const double nodal_area = rNode.Has(NODAL_AREA) ? rNode.GetValue(NODAL_AREA) : 1.0;
                        const double gap = rNode.FastGetSolutionStepValue(WEIGHTED_GAP)/nodal_area;
                        const array_1d<double, 3>& r_normal = rNode.FastGetSolutionStepValue(NORMAL);
                        const double contact_force = inner_prod(r_total_force, r_normal);
                        const double contact_pressure = contact_force/rNode.GetValue(NODAL_MAUX);

                        const bool is_penetrating = gap < - gap_tolerance_factor * rNode.FastGetSolutionStepValue(NODAL_H);
                        // The tied nodes are released when the traction is larger than the limit, and tied again if they penetrate. In contact a compression is required
                        const bool is_active = is_mesh_tying && rNode.Is(ACTIVE) ? contact_pressure <= - auxiliary_check : is_penetrating || (!is_mesh_tying && contact_pressure < auxiliary_check);
                        if (is_active) {
                            // We save the contact force
                            rNode.SetValue(CONTACT_FORCE, contact_force/rNode.GetValue(NODAL_PAUX) * r_normal);
                            rNode.SetValue(NORMAL_CONTACT_STRESS, contact_pressure);
                            if (rNode.IsNot(ACTIVE)) {
                                rNode.Set(ACTIVE, true);
                                return 1;
                            }
                        } else {
                            if (rNode.Is(ACTIVE)) {
                                rNode.Set(ACTIVE, false);
                                return 1;
                            }
                        }
                    }
                    return 0;
                });
            } else { // If frictional
                using TwoReduction = CombinedReduction<SumReduction<IndexType>, SumReduction<IndexType>>;
                std::tie(is_active_set_converged, is_slip_converged) = block_for_each<TwoReduction>(r_nodes_array, [&](Node& rNode) {
                    if (rNode.Is(SLAVE)) {
                        const double auxiliary_check = young_modulus > 0.0 ? -(reaction_check_stiffness_factor * young_modulus) : 0.0;
                        // The contact force corresponds with the reaction in the normal direction
                        const array_1d<double, 3>& r_total_force = rNode.FastGetSolutionStepValue(REACTION);

                        const double nodal_area = rNode.Has(NODAL_AREA) ? rNode.GetValue(NODAL_AREA) : 1.0;
                        const double gap = rNode.FastGetSolutionStepValue(WEIGHTED_GAP)/nodal_area;
                        const array_1d<double, 3>& r_normal = rNode.FastGetSolutionStepValue(NORMAL);
                        const double contact_force = inner_prod(r_total_force, r_normal);
                        const double normal_contact_pressure = contact_force/rNode.GetValue(NODAL_MAUX);

                        if (normal_contact_pressure < auxiliary_check || gap < - gap_tolerance_factor * rNode.FastGetSolutionStepValue(NODAL_H)) { // NOTE: This could be conflictive (< or <=)
                            // We save the contact force
                            rNode.SetValue(CONTACT_FORCE, r_total_force/rNode.GetValue(NODAL_PAUX));
                            rNode.SetValue(NORMAL_CONTACT_STRESS, normal_contact_pressure);
                            if (rNode.IsNot(ACTIVE)) {
                                rNode.Set(ACTIVE, true);
                                return std::make_tuple(1,0);
                            }

                            // The friction coefficient
                            const double tangential_contact_pressure = norm_2(r_total_force - contact_force * r_normal)/rNode.GetValue(NODAL_MAUX);
                            const bool is_slip = rNode.Is(SLIP);
                            const double mu = rNode.GetValue(FRICTION_COEFFICIENT);

                            if (tangential_contact_pressure <= - mu * contact_force) { // STICK CASE // TODO: Check the <=
                                rNode.SetValue(TANGENTIAL_CONTACT_STRESS, tangential_contact_pressure);
                                if (is_slip) {
                                    rNode.Set(SLIP, false);
                                    return std::make_tuple(0,1);
                                }
                            } else { // SLIP CASE
                                rNode.SetValue(TANGENTIAL_CONTACT_STRESS, - mu * contact_force);
                                if (!is_slip) {
                                    rNode.Set(SLIP, true);
                                    return std::make_tuple(0,1);
                                }
                            }
                        } else {
                            if (rNode.Is(ACTIVE)) {
                                rNode.Set(ACTIVE, false);
                                rNode.Reset(SLIP);
                                return std::make_tuple(1,0);
                            }
                        }
                    }
                    return std::make_tuple(0,0);
                });
            }

            // We set the constraints active and inactive in function of the active set
            auto& r_conditions_array = rModelPart.GetSubModelPart("ComputingContact").Conditions();
            const IndexType number_of_reactivated_constraints = block_for_each<SumReduction<IndexType>>(r_conditions_array, [&](Condition& rCond) {
                const auto& r_slave_geometry = rCond.GetGeometry().GetGeometryPart(CouplingGeometryType::Master);
                std::size_t counter = 0;
                for (auto& r_node : r_slave_geometry) {
                    if (r_node.IsNot(ACTIVE)) {
                        ++counter;
                    }
                }

                // In case of traction we deactivate, and we activate again if any node is active
                const bool is_active = counter < r_slave_geometry.size();
                if (is_active != rCond.IsActive()) {
                    KRATOS_ERROR_IF_NOT(rCond.Has(CONSTRAINT_POINTER)) << "Contact conditions must have defined CONSTRAINT_POINTER" << std::endl;
                    auto p_const = rCond.GetValue(CONSTRAINT_POINTER);
                    rCond.Set(ACTIVE, is_active);
                    p_const->Set(ACTIVE, is_active);
                    p_const->Set(MODIFIED, is_active);
                    return is_active ? 1 : 0;
                }
                return 0;
            });

            // The constraints are imposed in the increments, so the nodes must be placed on the constraints activated again
            if (number_of_reactivated_constraints > 0) {
                ApplyReactivatedConstraints(rModelPart);
                is_active_set_converged += number_of_reactivated_constraints;
            }

            // We save to the process info if the active set has converged
            const bool active_set_converged = (is_active_set_converged == 0 ? true : false);
            const bool slip_set_converged = (is_slip_converged == 0 ? true : false);

            if (rModelPart.GetCommunicator().MyPID() == 0 && this->GetEchoLevel() > 0) {
                if (active_set_converged) {
                    KRATOS_INFO("MPCContactCriteria")  << BOLDFONT("\tActive set") << " convergence is " << BOLDFONT(FGRN("achieved")) << std::endl;
                } else {
                    KRATOS_INFO("MPCContactCriteria")  << BOLDFONT("\tActive set") << " convergence is " << BOLDFONT(FRED("not achieved")) << std::endl;
                }
                if (slip_set_converged) {
                    KRATOS_INFO("MPCContactCriteria")  << BOLDFONT("\tSlip set") << " convergence is " << BOLDFONT(FGRN("achieved")) << std::endl;
                } else {
                    KRATOS_INFO("MPCContactCriteria")  << BOLDFONT("\tSlip set") << " convergence is " << BOLDFONT(FRED("not achieved")) << std::endl;
                }
            }

            return (active_set_converged && slip_set_converged);
        }

        return true;
    }

    /**
     * @brief This function initialize the convergence criteria
     * @param rModelPart The model part of interest
     */
    void Initialize(ModelPart& rModelPart) override
    {
        BaseType::Initialize(rModelPart);
    }

    /**
     * @brief This method provides the defaults parameters to avoid conflicts between the different constructors
     * @return The default parameters
     */
    Parameters GetDefaultParameters() const override
    {
        Parameters default_parameters = Parameters(R"(
        {
            "name" : "mpc_contact_criteria"
        })" );

        // Getting base class default parameters
        const Parameters base_default_parameters = BaseType::GetDefaultParameters();
        default_parameters.RecursivelyAddMissingParameters(base_default_parameters);
        return default_parameters;
    }

    /**
     * @brief Returns the name of the class as used in the settings (snake_case format)
     * @return The name of the class
     */
    static std::string Name()
    {
        return "mpc_contact_criteria";
    }

    ///@}
    ///@name Access
    ///@{

    ///@}
    ///@name Inquiry
    ///@{

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "MPCContactCriteria";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}
protected:
    ///@name Protected static Member Variables
    ///@{

    ///@}
    ///@name Protected member Variables
    ///@{

    ///@}
    ///@name Protected Operators
    ///@{

    ///@}
    ///@name Protected Operations
    ///@{

    /**
     * @brief This method assigns settings to member variables
     * @param ThisParameters Parameters that are assigned to the member variables
     */
    void AssignSettings(const Parameters ThisParameters) override
    {
        BaseType::AssignSettings(ThisParameters);
    }

    ///@}
private:
    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief This method computes the weighted gap in the nodes of the problem
     * @param rModelPart Reference to the ModelPart containing the contact problem.
     */
    void ComputeWeightedGap(ModelPart& rModelPart)
    {
        auto& r_nodes_array = rModelPart.GetSubModelPart("Contact").Nodes();
        // Set to zero the weighted gap
        if (rModelPart.Is(SLIP)) {
            // Reset
            VariableUtils().SetHistoricalVariableToZero(WEIGHTED_GAP, r_nodes_array);
            VariableUtils().SetHistoricalVariableToZero(WEIGHTED_SLIP, r_nodes_array);
        } else {
            VariableUtils().SetHistoricalVariableToZero(WEIGHTED_GAP, r_nodes_array);
        }

        // Compute the contribution
        ContactUtilities::ComputeExplicitContributionConditions(rModelPart.GetSubModelPart("ComputingContact"));
    }

    /**
     * @brief This method sets the slave DoFs of the constraints activated again (MODIFIED) to the value given by the constraints
     * @details As in the prediction, the contributions of all the constraints of the DoF are added. The DoFs with any inactive constraint are free, and they are not modified
     * @param rModelPart Reference to the ModelPart containing the contact problem.
     */
    void ApplyReactivatedConstraints(ModelPart& rModelPart)
    {
        const auto& r_process_info = rModelPart.GetProcessInfo();
        auto& r_conditions_array = rModelPart.GetSubModelPart("ComputingContact").Conditions();

        // The DoFs to be modified
        std::unordered_map<Dof<double>*, double> slave_values;
        for (auto& r_cond : r_conditions_array) {
            auto p_const = r_cond.GetValue(CONSTRAINT_POINTER);
            if (p_const->Is(MODIFIED)) {
                for (auto& p_dof : p_const->GetSlaveDofsVector()) {
                    if (!p_dof->IsFixed()) slave_values[&*p_dof] = 0.0;
                }
                p_const->Set(MODIFIED, false);
            }
        }
        for (auto& r_cond : r_conditions_array) {
            if (!r_cond.IsActive()) {
                for (auto& p_dof : r_cond.GetValue(CONSTRAINT_POINTER)->GetSlaveDofsVector()) {
                    slave_values.erase(&*p_dof);
                }
            }
        }

        // The values given by the constraints
        Matrix relation_matrix;
        Vector constant_vector;
        for (auto& r_cond : r_conditions_array) {
            if (r_cond.IsActive()) {
                auto p_const = r_cond.GetValue(CONSTRAINT_POINTER);
                p_const->CalculateLocalSystem(relation_matrix, constant_vector, r_process_info);
                const auto& r_slave_dofs = p_const->GetSlaveDofsVector();
                const auto& r_master_dofs = p_const->GetMasterDofsVector();
                for (IndexType i = 0; i < r_slave_dofs.size(); ++i) {
                    auto it_value = slave_values.find(&*r_slave_dofs[i]);
                    if (it_value != slave_values.end()) {
                        it_value->second += constant_vector[i];
                        for (IndexType j = 0; j < r_master_dofs.size(); ++j) {
                            it_value->second += relation_matrix(i, j) * r_master_dofs[j]->GetSolutionStepValue();
                        }
                    }
                }
            }
        }
        for (auto& r_value : slave_values) {
            r_value.first->GetSolutionStepValue() = r_value.second;
        }
    }

    /**
     * @brief This method computes the weighted gap in the nodes of the problem
     * @param rModelPart Reference to the ModelPart containing the contact problem.
     * @param rCounter Reference to the counter
     */
    void CounterContactModelParts(
        ModelPart& rModelPart,
        std::size_t& rCounter
        )
    {
        for (auto& r_name : rModelPart.GetSubModelPartNames()) {
            if (r_name.find("ContactSub") != std::string::npos && r_name.find("ComputingContactSub") == std::string::npos) {
                ++rCounter;
            }
            auto& r_sub = rModelPart.GetSubModelPart(r_name);
            if (r_sub.IsSubModelPart()) {
                CounterContactModelParts(r_sub, rCounter);
            }
        }
    }

    ///@}
}; // Class MPCContactCriteria

///@name Explicit Specializations
///@{

}  // namespace Kratos

