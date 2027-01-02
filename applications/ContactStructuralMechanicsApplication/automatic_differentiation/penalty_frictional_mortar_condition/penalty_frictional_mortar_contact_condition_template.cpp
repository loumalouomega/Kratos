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
/* Mortar includes */
#include "custom_utilities/mortar_explicit_contribution_utilities.h"
#include "custom_utilities/uzawa_condition_utilities.h"
#include "custom_conditions/penalty_frictional_mortar_contact_condition.h"
#include "utilities/atomic_utilities.h"

namespace Kratos
{
/************************************* OPERATIONS **********************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
Condition::Pointer PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesPointerType pProperties ) const
{
    return Kratos::make_intrusive< PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster > >( NewId, this->GetParentGeometry().Create( rThisNodes ), pProperties );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
Condition::Pointer PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::Create(
    IndexType NewId,
    GeometryPointerType pGeom,
    PropertiesPointerType pProperties) const
{
    return Kratos::make_intrusive< PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster> >( NewId, pGeom, pProperties );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
Condition::Pointer PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::Create(
    IndexType NewId,
    GeometryPointerType pGeom,
    PropertiesType::Pointer pProperties,
    GeometryType::Pointer pMasterGeom ) const
{
    return Kratos::make_intrusive< PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster> >( NewId, pGeom, pProperties, pMasterGeom );
}

/************************************* DESTRUCTOR **********************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::~PenaltyMethodFrictionalMortarContactCondition( )
= default;

//************************** STARTING - ENDING  METHODS ***************************//
/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY;

    BaseType::Initialize(rCurrentProcessInfo);

    // We initailize the previous mortar operators
    mPreviousMortarOperators.Initialize();

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY;

    BaseType::InitializeSolutionStep(rCurrentProcessInfo);

    // Compute the previous mortar operators
    if (!mPreviousMortarOperatorsInitialized) {
        ComputePreviousMortarOperators(rCurrentProcessInfo);
        mPreviousMortarOperatorsInitialized = true;
    }

    // There is not any slip at the beginning of the step, so the offset of the previous step is not valid
    if (this->Has(UZAWA_PAIR_SLIP_OFFSET)) this->SetValue(UZAWA_PAIR_SLIP_OFFSET, ZeroMatrix(TNumNodes, 3));

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY;

    BaseType::FinalizeSolutionStep(rCurrentProcessInfo);

    // Compute the previous mortar operators
    mPreviousMortarOperators.Initialize(); // If the pair is not integrated the operators are zero, not the ones of an older step
    ComputePreviousMortarOperators(rCurrentProcessInfo);

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::AddExplicitContribution(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY;

    MortarExplicitContributionUtilities<TDim, TNumNodes, FrictionalCase::FRICTIONAL_PENALTY, TNormalVariation, TNumNodesMaster>::AddExplicitContributionOfMortarFrictionalCondition(this, rCurrentProcessInfo, mPreviousMortarOperators, false, false);

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< SizeType TDim, SizeType TNumNodes, bool TNormalVariation, SizeType TNumNodesMaster >
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation,TNumNodesMaster>::AddExplicitContribution(
    const VectorType& rRHSVector,
    const Variable<VectorType>& rRHSVariable,
    const Variable<double>& rDestinationVariable,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY;

    // TODO: Add something if necessary

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template< SizeType TDim, SizeType TNumNodes, bool TNormalVariation, SizeType TNumNodesMaster >
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation,TNumNodesMaster>::AddExplicitContribution(
    const VectorType& rRHSVector,
    const Variable<VectorType>& rRHSVariable,
    const Variable<array_1d<double, 3>>& rDestinationVariable,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY;

    // Computing the force residual
    if (rRHSVariable == RESIDUAL_VECTOR && rDestinationVariable == FORCE_RESIDUAL) {
        if (this->Is(ACTIVE)) {
            // Getting geometries
            GeometryType& r_slave_geometry = this->GetParentGeometry();
            GeometryType& r_master_geometry = this->GetPairedGeometry();

            for ( IndexType i_master = 0; i_master < TNumNodesMaster; ++i_master ) {
                Node& r_master_node = r_master_geometry[i_master];
                const IndexType index = TDim * i_master;

                array_1d<double, 3>& r_force_residual = r_master_node.FastGetSolutionStepValue(FORCE_RESIDUAL);

                for (IndexType j = 0; j < TDim; ++j) {
                    AtomicAdd(r_force_residual[j], rRHSVector[index + j]);
                }
            }
            for ( IndexType i_slave = 0; i_slave < TNumNodes; ++i_slave ) {
                Node& r_slave_node = r_slave_geometry[i_slave];
                const IndexType index = TDim * (TNumNodesMaster + i_slave);

                array_1d<double, 3>& r_force_residual = r_slave_node.FastGetSolutionStepValue(FORCE_RESIDUAL);

                for (IndexType j = 0; j < TDim; ++j) {
                    AtomicAdd(r_force_residual[j], rRHSVector[index + j]);
                }
            }
        }
    }

    KRATOS_CATCH("")
}


/***********************************************************************************/
/***********************************************************************************/

template< SizeType TDim, SizeType TNumNodes, bool TNormalVariation, SizeType TNumNodesMaster >
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation,TNumNodesMaster>::ComputePreviousMortarOperators(const ProcessInfo& rCurrentProcessInfo)
{
    const IndexType integration_order = this->GetProperties().Has(INTEGRATION_ORDER_CONTACT) ? this->GetProperties().GetValue(INTEGRATION_ORDER_CONTACT) : 2;
    MortarExplicitContributionUtilities<TDim, TNumNodes, FrictionalCase::FRICTIONAL_PENALTY, TNormalVariation, TNumNodesMaster>::ComputePreviousMortarOperators(this, rCurrentProcessInfo, mPreviousMortarOperators, integration_order, this->IsAxisymmetric());
}

/***********************************************************************************/
/***********************************************************************************/

template< SizeType TDim, SizeType TNumNodes, bool TNormalVariation, SizeType TNumNodesMaster >
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation,TNumNodesMaster>::Calculate(
    const Variable<Vector>& rVariable,
    Vector& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    if (!UzawaConditionUtilities<TDim, TNumNodes, FrictionalCase::FRICTIONAL_PENALTY, TNormalVariation, TNumNodesMaster>::CalculatePairVariable(rVariable, rOutput, this, this->IsAxisymmetric(), rCurrentProcessInfo)) {
        BaseType::Calculate(rVariable, rOutput, rCurrentProcessInfo);
    }

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< SizeType TDim, SizeType TNumNodes, bool TNormalVariation, SizeType TNumNodesMaster >
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation,TNumNodesMaster>::Calculate(
    const Variable<Matrix>& rVariable,
    Matrix& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    if (rVariable == PAIR_WEIGHTED_SLIP) {
        UzawaConditionUtilities<TDim, TNumNodes, FrictionalCase::FRICTIONAL_PENALTY, TNormalVariation, TNumNodesMaster>::CalculatePairWeightedSlip(rOutput, this, mPreviousMortarOperators);
    } else {
        BaseType::Calculate(rVariable, rOutput, rCurrentProcessInfo);
    }

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< SizeType TDim, SizeType TNumNodes, bool TNormalVariation, SizeType TNumNodesMaster >
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation,TNumNodesMaster>::AddAdditionalLocalContributions(
    Matrix& rLocalLHS,
    Vector& rLocalRHS,
    const MortarConditionMatrices& rMortarConditionMatrices,
    const DerivativeDataType& rDerivativeData,
    const bool ComputeLHS,
    const bool ComputeRHS
    ) const
{
    KRATOS_TRY

    // With the Uzawa outer loop the stored multipliers are considered
    const bool is_uzawa = IsUzawa();

    KRATOS_ERROR_IF(is_uzawa && this->IsAxisymmetric()) << "The Uzawa multiplier is not available for axisymmetric conditions" << std::endl;

    const GeometryType& r_slave_geometry = this->GetParentGeometry();

    // The part of the gap and the slip of this pair that is compensated by the other pairs of the node, it must not generate traction
    const bool has_gap_offset = this->Has(UZAWA_PAIR_GAP_OFFSET);
    const bool has_slip_offset = this->Has(UZAWA_PAIR_SLIP_OFFSET);

    // The relative motion of both sides since the previous step (see UzawaConditionUtilities::CalculatePairWeightedSlip)
    const BoundedMatrix<double, TNumNodes, TDim> x1 = rDerivativeData.X1 + rDerivativeData.u1;
    const BoundedMatrix<double, TNumNodesMaster, TDim> x2 = rDerivativeData.X2 + rDerivativeData.u2;
    const auto& r_previous_D = mPreviousMortarOperators.DOperator;
    const auto& r_previous_M = mPreviousMortarOperators.MOperator;
    const BoundedMatrix<double, TNumNodes, TDim> motion = prod(r_previous_M, x2) - prod(r_previous_D, x1);

    // The relative position of both sides, for the weighted gap
    const BoundedMatrix<double, TNumNodes, TDim> relative_position = prod(rMortarConditionMatrices.DOperator, x1) - prod(rMortarConditionMatrices.MOperator, x2);

    for (IndexType i_lm = 0; i_lm < TNumNodes; ++i_lm) {
        const Node& r_node = r_slave_geometry[i_lm];
        const bool is_active = r_node.Is(ACTIVE);

        // With the Uzawa outer loop the friction limit is constant during the inner problem. If the node opens its friction is kept until the multiplier is updated, otherwise the force jumps and the active set can cycle
        if (!is_active && !(is_uzawa && r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) < 0.0)) continue;

        const double dynamic_factor = r_node.GetValue(DYNAMIC_FACTOR);
        const double mu = r_node.GetValue(FRICTION_COEFFICIENT);
        const double epsilon = rDerivativeData.PenaltyParameter[i_lm];
        const double tangent_epsilon = rDerivativeData.TangentFactor * epsilon;
        const array_1d<double, TDim> normal = row(rDerivativeData.NormalSlave, i_lm);
        const array_1d<double, TDim> node_motion = row(motion, i_lm);
        const array_1d<double, TDim> node_relative_position = row(relative_position, i_lm);

        // The normal traction that is not already in the penalty condition
        const double gap_offset = has_gap_offset ? this->GetValue(UZAWA_PAIR_GAP_OFFSET)[i_lm] : 0.0;
        const double multiplier = is_uzawa && is_active ? r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER) - epsilon * gap_offset : 0.0;

        // The trial tangent traction of the pair. Without the Uzawa loop the stored traction is the one of the previous step
        array_1d<double, 3> stored_traction = ZeroVector(3);
        if (is_uzawa) noalias(stored_traction) = r_node.FastGetSolutionStepValue(UZAWA_TANGENT_MULTIPLIER);
        else if (r_node.SolutionStepsDataHas(AUGMENTED_TANGENT_CONTACT_PRESSURE)) noalias(stored_traction) = r_node.FastGetSolutionStepValue(AUGMENTED_TANGENT_CONTACT_PRESSURE, 1);
        array_1d<double, TDim> predictor;
        for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) {
            const double slip_offset = has_slip_offset ? this->GetValue(UZAWA_PAIR_SLIP_OFFSET)(i_lm, i_dim) : 0.0;
            predictor[i_dim] = stored_traction[i_dim] + tangent_epsilon * (node_motion[i_dim] - slip_offset);
        }
        const double normal_predictor = inner_prod(normal, predictor);
        const array_1d<double, TDim> trial = predictor - normal_predictor * normal;

        // The stick/slip state, the Coulomb limit and the direction of the slip
        bool is_slip;
        bool variable_limit = false; // If the limit depends on the current gap
        double slip_factor = 1.0; // The Coulomb limit divided by the norm of the trial traction
        array_1d<double, TDim> direction = ZeroVector(TDim);
        if (is_uzawa) { // The stored multiplier is considered, so the limit is constant during the inner problem
            const double limit = - mu * r_node.FastGetSolutionStepValue(UZAWA_NORMAL_MULTIPLIER);
            const double norm_trial = norm_2(trial);
            is_slip = norm_trial > limit;
            if (is_slip) {
                noalias(direction) = trial/norm_trial;
                slip_factor = limit/norm_trial;
            }
        } else { // The ones of the node (see ActiveSetUtilities::ComputePenaltyFrictionalActiveSet). Some of the pairs of an active node can be in tension, so the limit is only valid for the sum of the pairs, and the traction of all of them is scaled with the same factor
            const array_1d<double, 3>& r_node_slip = r_node.GetValue(TANGENT_SLIP);
            array_1d<double, TDim> node_trial;
            for (IndexType i_dim = 0; i_dim < TDim; ++i_dim) node_trial[i_dim] = tangent_epsilon * r_node_slip[i_dim];
            node_trial -= inner_prod(normal, node_trial) * normal;
            const double norm_node_trial = norm_2(node_trial);
            const double norm_node_traction = norm_2(r_node.GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE));
            is_slip = norm_node_traction < (1.0 - 1.0e-12) * norm_node_trial;
            if (is_slip) {
                noalias(direction) = node_trial/norm_node_trial;
                slip_factor = norm_node_traction/norm_node_trial;
                variable_limit = norm_node_traction > 0.0 && norm_node_traction >= - (1.0 - 1.0e-12) * mu * r_node.GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE);
            }
        }

        array_1d<double, TDim> traction = slip_factor * trial;
        noalias(traction) += multiplier * normal;
        traction *= dynamic_factor;

        const auto delta_traction = [&](const IndexType IndexDerivative) {
            constexpr IndexType slave_size = TDim * TNumNodes;

            // The derivatives of the relative motion and of the normal
            array_1d<double, TDim> delta_motion = ZeroVector(TDim);
            array_1d<double, TDim> delta_normal = ZeroVector(TDim);
            if (IndexDerivative < slave_size) {
                const IndexType node_index = IndexDerivative/TDim;
                delta_motion[IndexDerivative%TDim] = - r_previous_D(i_lm, node_index);
                if constexpr (TNormalVariation) noalias(delta_normal) = row(rDerivativeData.DeltaNormalSlave[IndexDerivative], i_lm);
            } else {
                const IndexType node_index = (IndexDerivative - slave_size)/TDim;
                delta_motion[(IndexDerivative - slave_size)%TDim] = r_previous_M(i_lm, node_index);
            }

            const array_1d<double, TDim> delta_predictor = tangent_epsilon * delta_motion;
            const double delta_normal_predictor = inner_prod(delta_normal, predictor) + inner_prod(normal, delta_predictor);
            array_1d<double, TDim> result = delta_predictor - delta_normal_predictor * normal - normal_predictor * delta_normal; // The derivative of the trial traction
            if (is_slip) {
                const array_1d<double, TDim> delta_trial = result;
                noalias(result) = slip_factor * (delta_trial - inner_prod(direction, delta_trial) * direction);
                if (variable_limit) { // The derivative of the limit. The sum of the pairs is the derivative of the one of the node
                    const array_1d<double, TDim> delta_D_x1 = prod(row(rMortarConditionMatrices.DeltaDOperator[IndexDerivative], i_lm), x1);
                    const array_1d<double, TDim> delta_M_x2 = prod(row(rMortarConditionMatrices.DeltaMOperator[IndexDerivative], i_lm), x2);
                    array_1d<double, TDim> delta_relative_position = delta_D_x1 - delta_M_x2;
                    if (IndexDerivative < slave_size) {
                        delta_relative_position[IndexDerivative%TDim] += rMortarConditionMatrices.DOperator(i_lm, IndexDerivative/TDim);
                    } else {
                        delta_relative_position[(IndexDerivative - slave_size)%TDim] -= rMortarConditionMatrices.MOperator(i_lm, (IndexDerivative - slave_size)/TDim);
                    }
                    noalias(result) += mu * epsilon * (inner_prod(delta_normal, node_relative_position) + inner_prod(normal, delta_relative_position)) * direction;
                }
            }
            noalias(result) += multiplier * delta_normal;
            result *= dynamic_factor;
            return result;
        };

        UzawaConditionUtilities<TDim, TNumNodes, FrictionalCase::FRICTIONAL_PENALTY, TNormalVariation, TNumNodesMaster>::AddTraction(rLocalLHS, rLocalRHS, rMortarConditionMatrices, i_lm, traction, delta_traction, ComputeLHS, ComputeRHS);
    }

    KRATOS_CATCH( "" );
}

/***************************** BEGIN AD REPLACEMENT ********************************/
/***********************************************************************************/

// replace_lhs

/****************************** END AD REPLACEMENT *********************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::CalculateLocalRHS(
    Vector& rLocalRHS,
    const MortarConditionMatrices& rMortarConditionMatrices,
    const DerivativeDataType& rDerivativeData,
    const IndexType rActiveInactive,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    StaticCalculateLocalRHS(this, rLocalRHS, rMortarConditionMatrices, rDerivativeData, rActiveInactive, rCurrentProcessInfo);
}

/***************************** BEGIN AD REPLACEMENT ********************************/
/***********************************************************************************/

// replace_rhs

/****************************** END AD REPLACEMENT *********************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& CurrentProcessInfo
    ) const
{
    KRATOS_TRY;

    if (rResult.size() != MatrixSize)
        rResult.resize( MatrixSize, false );

    IndexType index = 0;

    /* ORDER - [ MASTER, SLAVE ] */
    const GeometryType& r_slave_geometry = this->GetParentGeometry();
    const GeometryType& r_master_geometry = this->GetPairedGeometry();

    // Master Nodes Displacement Equation IDs
    for ( IndexType i_master = 0; i_master < TNumNodesMaster; ++i_master ) { // NOTE: Assuming same number of nodes for master and slave
        const Node& r_master_node = r_master_geometry[i_master];
        rResult[index++] = r_master_node.GetDof( DISPLACEMENT_X ).EquationId( );
        rResult[index++] = r_master_node.GetDof( DISPLACEMENT_Y ).EquationId( );
        if constexpr (TDim == 3) rResult[index++] = r_master_node.GetDof( DISPLACEMENT_Z ).EquationId( );
    }

    // Slave Nodes Displacement Equation IDs
    for ( IndexType i_slave = 0; i_slave < TNumNodes; ++i_slave ) {
        const Node& r_slave_node = r_slave_geometry[ i_slave ];
        rResult[index++] = r_slave_node.GetDof( DISPLACEMENT_X ).EquationId( );
        rResult[index++] = r_slave_node.GetDof( DISPLACEMENT_Y ).EquationId( );
        if constexpr (TDim == 3) rResult[index++] = r_slave_node.GetDof( DISPLACEMENT_Z ).EquationId( );
    }

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::GetDofList(
    DofsVectorType& rConditionalDofList,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_TRY;

    if (rConditionalDofList.size() != MatrixSize)
        rConditionalDofList.resize( MatrixSize );

    IndexType index = 0;

    /* ORDER - [ MASTER, SLAVE ] */
    const GeometryType& r_slave_geometry = this->GetParentGeometry();
    const GeometryType& r_master_geometry = this->GetPairedGeometry();

    // Master Nodes Displacement Equation IDs
    for ( IndexType i_master = 0; i_master < TNumNodesMaster; ++i_master ){ // NOTE: Assuming same number of nodes for master and slave
        const Node& r_master_node = r_master_geometry[i_master];
        rConditionalDofList[index++] = r_master_node.pGetDof( DISPLACEMENT_X );
        rConditionalDofList[index++] = r_master_node.pGetDof( DISPLACEMENT_Y );
        if constexpr (TDim == 3) rConditionalDofList[index++] = r_master_node.pGetDof( DISPLACEMENT_Z );
    }

    // Slave Nodes Displacement Equation IDs
    for ( IndexType i_slave = 0; i_slave < TNumNodes; ++i_slave ) {
        const Node& r_slave_node = r_slave_geometry[ i_slave ];
        rConditionalDofList[index++] = r_slave_node.pGetDof( DISPLACEMENT_X );
        rConditionalDofList[index++] = r_slave_node.pGetDof( DISPLACEMENT_Y );
        if constexpr (TDim == 3) rConditionalDofList[index++] = r_slave_node.pGetDof( DISPLACEMENT_Z );
    }

    KRATOS_CATCH( "" );
}

/***********************************************************************************/
/***********************************************************************************/

template< std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
int PenaltyMethodFrictionalMortarContactCondition<TDim,TNumNodes,TNormalVariation, TNumNodesMaster>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    // Base class checks for positive Jacobian and Id > 0
    int ierr = BaseType::Check(rCurrentProcessInfo);
    if(ierr != 0) return ierr;

    // Check that the element's nodes contain all required SolutionStepData and Degrees of freedom
    const GeometryType& r_slave_geometry = this->GetParentGeometry();
    for ( IndexType i = 0; i < TNumNodes; ++i ) {
        const Node& r_node = r_slave_geometry[i];
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(WEIGHTED_SLIP, r_node)
    }

    return ierr;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template class PenaltyMethodFrictionalMortarContactCondition<2, 2, false, 2>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 3, false, 3>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 4, false, 4>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 3, false, 4>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 4, false, 3>;
template class PenaltyMethodFrictionalMortarContactCondition<2, 2, true,  2>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 3, true,  3>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 4, true,  4>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 3, true,  4>;
template class PenaltyMethodFrictionalMortarContactCondition<3, 4, true,  3>;

} // Namespace Kratos
