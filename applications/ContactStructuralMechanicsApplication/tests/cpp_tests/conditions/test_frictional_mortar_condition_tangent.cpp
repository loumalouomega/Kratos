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
#include <cmath>

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/line_2d_2.h"
#include "geometries/triangle_3d_3.h"
#include "geometries/quadrilateral_3d_4.h"
#include "utilities/math_utils.h"
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"
#include "tests/cpp_tests/frictional_laws/slip_weakening_test_frictional_law.h"
#include "contact_structural_mechanics_application_variables.h"
#include "custom_frictional_laws/coulomb_frictional_law.h"
#include "custom_frictional_laws/capped_coulomb_frictional_law.h"
#include "custom_frictional_laws/tresca_frictional_law.h"
#include "custom_frictional_laws/smooth_capped_coulomb_frictional_law.h"
#include "custom_frictional_laws/power_law_frictional_law.h"
#include "custom_frictional_laws/wanheim_bay_frictional_law.h"
#include "custom_frictional_laws/static_dynamic_coulomb_frictional_law.h"
#include "custom_frictional_laws/slip_weakening_frictional_law.h"
#include "custom_frictional_laws/stribeck_frictional_law.h"
#include "custom_frictional_laws/rate_and_state_frictional_law.h"
#include "custom_frictional_laws/wear_coulomb_frictional_law.h"
#include "custom_frictional_laws/thermal_coulomb_frictional_law.h"
#include "custom_frictional_laws/orthotropic_coulomb_frictional_law.h"
#include "custom_frictional_laws/dahl_frictional_law.h"
#include "custom_frictional_laws/lugre_frictional_law.h"
#include "custom_conditions/ALM_frictional_mortar_contact_condition.h"
#include "custom_conditions/penalty_frictional_mortar_contact_condition.h"

namespace Kratos::Testing
{
namespace
{

/// States of the slave nodes
enum class NodalState { INACTIVE, STICK, SLIP };

/// Reproducible values in [-1, 1]
double Sample(int& rSeed)
{
    ++rSeed;
    return std::sin(12.9898 * rSeed + 0.5) * std::cos(4.1414 * rSeed * rSeed);
}

/// Exposes the local contributions of the condition, in order to define directly the mortar operators and their derivatives
template<class TCondition>
class LocalSystemTestCondition
    : public TCondition
{
public:
    using OperatorsType = typename TCondition::MortarConditionMatrices;
    using DataType = typename TCondition::DerivativeDataType;

    LocalSystemTestCondition(
        Geometry<Node>::Pointer pSlave,
        Properties::Pointer pProperties,
        Geometry<Node>::Pointer pMaster
        ) : TCondition(1, pSlave, pProperties, pMaster)
    {
    }

    using TCondition::CalculateLocalLHS;
    using TCondition::CalculateLocalRHS;
    using TCondition::GetActiveInactiveValue;
    using TCondition::mPreviousMortarOperators;
};

template<std::size_t TDim>
Geometry<Node>::Pointer CreateGeometry(
    ModelPart& rModelPart,
    const std::size_t NumberOfNodes,
    const std::size_t FirstId,
    const double Height
    )
{
    const array_1d<double, 4> x{0.0, 1.0, 1.1, 0.1};
    const array_1d<double, 4> y{0.0, 0.0, 1.0, 0.9};
    PointerVector<Node> nodes;
    for (std::size_t i = 0; i < NumberOfNodes; ++i) {
        nodes.push_back(TDim == 2 ? rModelPart.CreateNewNode(FirstId + i, x[i], Height, 0.0) : rModelPart.CreateNewNode(FirstId + i, x[i], y[i], Height));
    }
    if (TDim == 2) return Kratos::make_shared<Line2D2<Node>>(nodes);
    if (NumberOfNodes == 3) return Kratos::make_shared<Triangle3D3<Node>>(nodes);
    return Kratos::make_shared<Quadrilateral3D4<Node>>(nodes);
}

/**
 * @brief It compares the LHS of the condition with the central differences of its RHS
 * @details The mortar operators (and the normals with TNormalVariation) are linear functions of the displacements. The unknowns are all of the order of one
 * @return The maximum error, relative to the maximum term of the LHS
 */
template<class TCondition, std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
double ComputeTangentError(
    FrictionalLaw::Pointer pLaw,
    const std::array<NodalState, 4>& rStates,
    const bool ObjectiveSlip,
    const double SlipFactor = 1.0
    )
{
    using ConditionType = LocalSystemTestCondition<TCondition>;
    constexpr std::size_t size = TCondition::MatrixSize;
    constexpr std::size_t size_displacements = TDim * (TNumNodes + TNumNodesMaster);

    int seed = 0;

    Model current_model;
    ModelPart& r_model_part = current_model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(NORMAL);
    r_model_part.AddNodalSolutionStepVariable(VECTOR_LAGRANGE_MULTIPLIER);
    r_model_part.AddNodalSolutionStepVariable(WEIGHTED_SLIP);

    auto p_properties = r_model_part.CreateNewProperties(1);
    p_properties->SetValue(FRICTIONAL_LAW, pLaw);
    p_properties->SetValue(FRICTION_COEFFICIENT, 0.3);
    p_properties->SetValue(TRESCA_FRICTION_THRESHOLD, 0.7);
    p_properties->SetValue(FRICTION_COHESION, 0.1);
    p_properties->SetValue(FRICTION_POWER_COEFFICIENT, 0.3);
    p_properties->SetValue(FRICTION_POWER_EXPONENT, 0.7);
    p_properties->SetValue(FRICTION_REFERENCE_PRESSURE, 1.0e-3);
    p_properties->SetValue(FRICTION_FACTOR, 0.6);
    p_properties->SetValue(FRICTION_SHEAR_YIELD_STRESS, 1.0);
    p_properties->SetValue(STATIC_FRICTION_COEFFICIENT, 0.4);
    p_properties->SetValue(DYNAMIC_FRICTION_COEFFICIENT, 0.25);
    p_properties->SetValue(FRICTION_DECAY_COEFFICIENT, 0.7);
    p_properties->SetValue(FRICTION_CRITICAL_SLIP, 1.4);
    p_properties->SetValue(STRIBECK_VELOCITY, 1.1);
    p_properties->SetValue(VISCOUS_FRICTION_COEFFICIENT, 0.05);
    p_properties->SetValue(RATE_STATE_DIRECT_EFFECT, 0.02);
    p_properties->SetValue(RATE_STATE_EVOLUTION_EFFECT, 0.03);
    p_properties->SetValue(REFERENCE_SLIP_VELOCITY, 0.1);
    p_properties->SetValue(MINIMUM_SLIP_VELOCITY, 1.0e-3);
    p_properties->SetValue(WORN_FRICTION_COEFFICIENT, 0.5);
    p_properties->SetValue(FRICTION_CRITICAL_WORK, 2.0);
    p_properties->SetValue(FRICTION_REFERENCE_TEMPERATURE, 20.0);
    p_properties->SetValue(FRICTION_LIMIT_TEMPERATURE, 220.0);
    p_properties->SetValue(FRICTION_TEMPERATURE_EXPONENT, 2.0);
    p_properties->SetValue(FRICTION_COEFFICIENT_2, 0.5);
    p_properties->SetValue(SLIP_POTENTIAL_COEFFICIENT_1, 0.6);
    p_properties->SetValue(SLIP_POTENTIAL_COEFFICIENT_2, 0.4);
    p_properties->SetValue(FRICTION_DIRECTION, array_1d<double, 3>{1.0, 0.5, 0.2});
    p_properties->SetValue(BRISTLE_STIFFNESS, 0.9);
    p_properties->SetValue(BRISTLE_DAMPING, 0.3);

    auto& r_process_info = r_model_part.GetProcessInfo();
    r_process_info[DELTA_TIME] = 0.8;
    r_process_info[OPERATOR_THRESHOLD] = ObjectiveSlip ? -1.0 : 1.0e6;

    ConditionType condition(CreateGeometry<TDim>(r_model_part, TNumNodes, 1, 0.0), p_properties, CreateGeometry<TDim>(r_model_part, TNumNodesMaster, 11, 0.0));
    auto& r_slave = condition.GetParentGeometry();

    // Base state
    typename ConditionType::OperatorsType base_operators;
    typename ConditionType::DataType base_data;
    BoundedMatrix<double, TNumNodes, TDim> base_lm;
    base_data.ScaleFactor = 1.7;
    base_data.TangentFactor = 0.4;
    for (std::size_t i = 0; i < TNumNodes; ++i) {
        base_data.PenaltyParameter[i] = 1.3 + 0.2 * i;
        array_1d<double, 3> normal = ZeroVector(3);
        for (std::size_t k = 0; k < TDim; ++k) normal[k] = 0.3 * Sample(seed) + (k == TDim - 1 ? 1.0 : 0.0);
        normal /= norm_2(normal);
        array_1d<double, 3> tangent = ZeroVector(3);
        for (std::size_t k = 0; k < TDim; ++k) tangent[k] = Sample(seed);
        tangent -= inner_prod(tangent, normal) * normal;
        tangent /= norm_2(tangent);
        for (std::size_t k = 0; k < TDim; ++k) {
            base_data.X1(i, k) = r_slave[i].Coordinates()[k];
            base_data.u1(i, k) = 0.3 * Sample(seed);
            base_data.u1old(i, k) = 0.3 * Sample(seed);
            base_data.NormalSlave(i, k) = normal[k];
            base_lm(i, k) = - 2.0 * normal[k] + 2.0 * tangent[k]; // The tangential part is bigger than the threshold
        }
        r_slave[i].FastGetSolutionStepValue(NORMAL) = normal;
        r_slave[i].SetValue(TANGENT_XI, tangent);
        r_slave[i].SetValue(DYNAMIC_FACTOR, 1.0);
        r_slave[i].SetValue(BRISTLE_DEFLECTION, 0.2 * tangent + 0.1 * normal);
        r_slave[i].SetValue(ACCUMULATED_SLIP, 0.2);
        r_slave[i].SetValue(RATE_STATE_VARIABLE, 3.0);
        r_slave[i].SetValue(FRICTIONAL_WORK, 1.0);
        r_slave[i].SetValue(TEMPERATURE, 100.0);
        r_slave[i].Set(ACTIVE, rStates[i] != NodalState::INACTIVE);
        r_slave[i].Set(SLIP, rStates[i] == NodalState::SLIP);
    }
    for (std::size_t i = 0; i < TNumNodesMaster; ++i) {
        for (std::size_t k = 0; k < TDim; ++k) {
            base_data.X2(i, k) = condition.GetPairedGeometry()[i].Coordinates()[k];
            base_data.u2(i, k) = 0.3 * Sample(seed);
            base_data.u2old(i, k) = 0.3 * Sample(seed);
        }
    }
    for (std::size_t i = 0; i < TNumNodes * TDim; ++i) {
        for (std::size_t j = 0; j < TNumNodes; ++j) for (std::size_t k = 0; k < TDim; ++k) base_data.DeltaNormalSlave[i](j, k) = TNormalVariation ? 0.2 * Sample(seed) : 0.0;
    }
    const auto fill = [&seed](auto& rMatrix, const double Diagonal, const double Factor) {
        for (std::size_t i = 0; i < rMatrix.size1(); ++i) for (std::size_t j = 0; j < rMatrix.size2(); ++j) rMatrix(i, j) = (i == j ? Diagonal : 0.0) + Factor * Sample(seed);
    };
    fill(base_operators.DOperator, 0.5, 0.05);
    fill(base_operators.MOperator, 0.5, 0.05);
    for (std::size_t i = 0; i < size_displacements; ++i) {
        fill(base_operators.DeltaDOperator[i], 0.0, 0.2);
        fill(base_operators.DeltaMOperator[i], 0.0, 0.2);
    }

    // The tangent of the penalty conditions considers that the projection keeps constant the tangential part of D * x1 - M * x2, so the variation of M is corrected in order to fulfill it
    if constexpr (size == size_displacements) {
        const BoundedMatrix<double, TNumNodes, TDim> x1 = base_data.X1 + base_data.u1;
        const Matrix x2 = base_data.X2 + base_data.u2;
        Matrix inverse_x2;
        double auxiliary_det;
        MathUtils<double>::GeneralizedInvertMatrix(x2, inverse_x2, auxiliary_det);
        for (std::size_t i = 0; i < size_displacements; ++i) { // ORDER - [ SLAVE, MASTER ]
            Matrix variation = prod(base_operators.DeltaDOperator[i], x1) - prod(base_operators.DeltaMOperator[i], x2);
            for (std::size_t j = 0; j < TNumNodes; ++j) {
                variation(j, i%TDim) += i < TNumNodes * TDim ? base_operators.DOperator(j, i/TDim) : - base_operators.MOperator(j, i/TDim - TNumNodes);
                const Vector normal = row(base_data.NormalSlave, j);
                const double normal_variation = inner_prod(row(variation, j), normal);
                noalias(row(variation, j)) -= normal_variation * normal;
            }
            noalias(base_operators.DeltaMOperator[i]) += prod(variation, inverse_x2);
        }
    }

    // The previous step. Without slip factor, there is no slip at all in the base state
    fill(condition.mPreviousMortarOperators.DOperator, 0.5, 0.05);
    fill(condition.mPreviousMortarOperators.MOperator, 0.5, 0.05);
    if (SlipFactor == 0.0) {
        noalias(condition.mPreviousMortarOperators.DOperator) = base_operators.DOperator;
        noalias(condition.mPreviousMortarOperators.MOperator) = base_operators.MOperator;
        noalias(base_data.u1old) = base_data.u1;
        noalias(base_data.u2old) = base_data.u2;
    }

    // The slip has the direction of the tangential traction, otherwise it is not a valid state and the law ignores the slip
    const BoundedMatrix<double, TNumNodes, TDim> slave_position = base_data.X1 + base_data.u1;
    const BoundedMatrix<double, TNumNodesMaster, TDim> master_position = base_data.X2 + base_data.u2;
    BoundedMatrix<double, TNumNodes, TDim> relative_motion;
    if (ObjectiveSlip) {
        noalias(relative_motion) = prod(base_operators.DOperator - condition.mPreviousMortarOperators.DOperator, slave_position) - prod(base_operators.MOperator - condition.mPreviousMortarOperators.MOperator, master_position);
    } else {
        const BoundedMatrix<double, TNumNodes, TDim> delta_u1 = base_data.u1 - base_data.u1old;
        const BoundedMatrix<double, TNumNodesMaster, TDim> delta_u2 = base_data.u2 - base_data.u2old;
        noalias(relative_motion) = prod(base_operators.MOperator, delta_u2) - prod(base_operators.DOperator, delta_u1);
    }
    for (std::size_t i = 0; i < TNumNodes; ++i) {
        const array_1d<double, TDim> normal = row(base_data.NormalSlave, i);
        const array_1d<double, TDim> normal_lm = inner_prod(row(base_lm, i), normal) * normal;
        const array_1d<double, TDim> tangent_lm = row(base_lm, i) - normal_lm;
        if (inner_prod(tangent_lm, row(relative_motion, i)) < 0.0) noalias(row(base_lm, i)) = normal_lm - tangent_lm;
    }

    // The state for a given perturbation of one unknown. ORDER - [ MASTER, SLAVE, LAMBDA ]
    auto operators = base_operators;
    auto data = base_data;
    const auto set_state = [&](const std::size_t Index, const double Perturbation) {
        operators = base_operators;
        data = base_data;
        auto lm = base_lm;
        if (Index < size_displacements) {
            const bool is_master = Index < TNumNodesMaster * TDim;
            const std::size_t local_index = is_master ? Index : Index - TNumNodesMaster * TDim;
            if (is_master) {
                data.u2(local_index/TDim, local_index%TDim) += Perturbation;
            } else {
                data.u1(local_index/TDim, local_index%TDim) += Perturbation;
                noalias(data.NormalSlave) += Perturbation * base_data.DeltaNormalSlave[local_index];
            }
            // The derivatives are ordered as [ SLAVE, MASTER ]
            const std::size_t delta_index = is_master ? local_index + TNumNodes * TDim : local_index;
            noalias(operators.DOperator) += Perturbation * base_operators.DeltaDOperator[delta_index];
            noalias(operators.MOperator) += Perturbation * base_operators.DeltaMOperator[delta_index];
        } else {
            const std::size_t local_index = Index - size_displacements;
            lm(local_index/TDim, local_index%TDim) += Perturbation;
        }
        for (std::size_t i = 0; i < TNumNodes; ++i) {
            auto& r_lm = r_slave[i].FastGetSolutionStepValue(VECTOR_LAGRANGE_MULTIPLIER);
            for (std::size_t k = 0; k < TDim; ++k) r_lm[k] = lm(i, k);
        }
    };

    const auto active_inactive = condition.GetActiveInactiveValue(r_slave);

    // The analytic one
    Matrix lhs = ZeroMatrix(size, size);
    set_state(0, 0.0);
    condition.CalculateLocalLHS(lhs, operators, data, active_inactive, r_process_info);

    // The numerical one
    const double delta = 1.0e-6;
    double error = 0.0;
    Vector rhs_plus(size), rhs_minus(size);
    for (std::size_t j = 0; j < size; ++j) {
        set_state(j, delta);
        condition.CalculateLocalRHS(rhs_plus, operators, data, active_inactive, r_process_info);
        set_state(j, -delta);
        condition.CalculateLocalRHS(rhs_minus, operators, data, active_inactive, r_process_info);
        for (std::size_t i = 0; i < size; ++i) {
            const double difference = std::abs(lhs(i, j) + (rhs_plus[i] - rhs_minus[i])/(2.0 * delta));
            if (!std::isfinite(difference)) return difference;
            error = std::max(error, difference);
        }
    }

    const double norm_lhs = norm_inf(lhs); // The penalty conditions do not have any contribution if all the nodes are inactive
    return norm_lhs > 0.0 ? error/norm_lhs : error;
}

/// Checks all the combinations of laws, states and slip definitions
template<class TCondition, std::size_t TDim, std::size_t TNumNodes, bool TNormalVariation, std::size_t TNumNodesMaster>
void CheckTangent(const bool HasNonObjectiveSlip)
{
    using NS = NodalState;
    const std::vector<std::array<NodalState, 4>> states {
        {NS::INACTIVE, NS::INACTIVE, NS::INACTIVE, NS::INACTIVE},
        {NS::STICK, NS::STICK, NS::STICK, NS::STICK},
        {NS::SLIP, NS::SLIP, NS::SLIP, NS::SLIP},
        {NS::SLIP, NS::STICK, NS::INACTIVE, NS::SLIP}
    };
    const std::vector<FrictionalLaw::Pointer> laws {
        Kratos::make_shared<CoulombFrictionalLaw>(),
        Kratos::make_shared<TrescaFrictionalLaw>(),
        Kratos::make_shared<CappedCoulombFrictionalLaw>(),
        Kratos::make_shared<SmoothCappedCoulombFrictionalLaw>(),
        Kratos::make_shared<PowerLawFrictionalLaw>(),
        Kratos::make_shared<WanheimBayFrictionalLaw>(),
        Kratos::make_shared<StaticDynamicCoulombFrictionalLaw>(),
        Kratos::make_shared<SlipWeakeningFrictionalLaw>(),
        Kratos::make_shared<StribeckFrictionalLaw>(),
        Kratos::make_shared<RateAndStateFrictionalLaw>(),
        Kratos::make_shared<WearCoulombFrictionalLaw>(),
        Kratos::make_shared<ThermalCoulombFrictionalLaw>(),
        Kratos::make_shared<OrthotropicCoulombFrictionalLaw>(),
        Kratos::make_shared<DahlFrictionalLaw>(),
        Kratos::make_shared<LuGreFrictionalLaw>(),
        Kratos::make_shared<SlipWeakeningTestFrictionalLaw>()
    };

    for (const auto& p_law : laws) {
        for (std::size_t i_state = 0; i_state < states.size(); ++i_state) {
            for (const bool objective : {true, false}) {
                if (!objective && !HasNonObjectiveSlip) continue;
                const double error = ComputeTangentError<TCondition, TDim, TNumNodes, TNormalVariation, TNumNodesMaster>(p_law, states[i_state], objective);
                EXPECT_LT(error, 1.0e-6) << p_law->Info() << " " << TDim << "D" << TNumNodes << "N" << TNumNodesMaster << "N. State: " << i_state << " Objective: " << objective << " Normal variation: " << TNormalVariation;
            }
        }
    }
}

template<template<std::size_t, std::size_t, bool, std::size_t> class TCondition, bool TNormalVariation>
void CheckTangentAllGeometries(const bool HasNonObjectiveSlip)
{
    CheckTangent<TCondition<2, 2, TNormalVariation, 2>, 2, 2, TNormalVariation, 2>(HasNonObjectiveSlip);
    CheckTangent<TCondition<3, 3, TNormalVariation, 3>, 3, 3, TNormalVariation, 3>(HasNonObjectiveSlip);
    CheckTangent<TCondition<3, 4, TNormalVariation, 4>, 3, 4, TNormalVariation, 4>(HasNonObjectiveSlip);
    CheckTangent<TCondition<3, 3, TNormalVariation, 4>, 3, 3, TNormalVariation, 4>(HasNonObjectiveSlip);
    CheckTangent<TCondition<3, 4, TNormalVariation, 3>, 3, 4, TNormalVariation, 3>(HasNonObjectiveSlip);
}

} // namespace

/**
* Checks the tangent matrix of the ALM frictional conditions
*/
KRATOS_TEST_CASE_IN_SUITE(ALMFrictionalConditionTangent, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangentAllGeometries<AugmentedLagrangianMethodFrictionalMortarContactCondition, false>(true);
}

KRATOS_TEST_CASE_IN_SUITE(ALMFrictionalConditionTangentNormalVariation, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangentAllGeometries<AugmentedLagrangianMethodFrictionalMortarContactCondition, true>(true);
}

/**
* Checks the tangent matrix of the penalty frictional conditions
*/
KRATOS_TEST_CASE_IN_SUITE(PenaltyFrictionalConditionTangent, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangentAllGeometries<PenaltyMethodFrictionalMortarContactCondition, false>(false);
}

KRATOS_TEST_CASE_IN_SUITE(PenaltyFrictionalConditionTangentNormalVariation, KratosContactStructuralMechanicsFastSuite)
{
    CheckTangentAllGeometries<PenaltyMethodFrictionalMortarContactCondition, true>(false);
}

/**
* Checks that without slip there are no NaN, and the tangent is still the right one if the law does not depend on the slip
*/
KRATOS_TEST_CASE_IN_SUITE(FrictionalConditionTangentZeroSlip, KratosContactStructuralMechanicsFastSuite)
{
    using ALMType = AugmentedLagrangianMethodFrictionalMortarContactCondition<3, 4, false, 4>;
    using PenaltyType = PenaltyMethodFrictionalMortarContactCondition<3, 4, false, 4>;
    const std::array<NodalState, 4> slip {NodalState::SLIP, NodalState::SLIP, NodalState::SLIP, NodalState::SLIP};

    KRATOS_EXPECT_LT((ComputeTangentError<ALMType, 3, 4, false, 4>(Kratos::make_shared<CoulombFrictionalLaw>(), slip, true, 0.0)), 1.0e-6);
    KRATOS_EXPECT_LT((ComputeTangentError<ALMType, 3, 4, false, 4>(Kratos::make_shared<CoulombFrictionalLaw>(), slip, false, 0.0)), 1.0e-6);
    // The norm and the direction of the slip are not differentiable without slip, so only the lack of NaN is checked
    KRATOS_EXPECT_TRUE(std::isfinite(ComputeTangentError<PenaltyType, 3, 4, false, 4>(Kratos::make_shared<TrescaFrictionalLaw>(), slip, true, 0.0)));
    KRATOS_EXPECT_TRUE(std::isfinite(ComputeTangentError<ALMType, 3, 4, false, 4>(Kratos::make_shared<SlipWeakeningTestFrictionalLaw>(), slip, true, 0.0)));
}

} // namespace Kratos::Testing
