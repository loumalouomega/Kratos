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
#include "includes/stream_serializer.h"

// Application includes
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
#include "tests/cpp_tests/contact_structural_mechanics_fast_suite.h"
#include "tests/cpp_tests/frictional_laws/slip_weakening_test_frictional_law.h"

namespace Kratos::Testing
{

namespace
{
/// Checks the derivatives of the law with central differences
void CheckFrictionalLawDerivatives(
    const FrictionalLaw& rLaw,
    const Node& rNode,
    const ProcessInfo& rProcessInfo
    )
{
    const double tolerance = 1.0e-6;
    const std::vector<double> pressures({-3.7e4, -12.5, -1.0e-2, 2.3});
    const std::vector<double> slips({1.0e-3, 0.25, 2.0});

    for (const double pressure : pressures) {
        for (const double slip : slips) {
            const auto threshold = [&](const double Pressure, const double Slip) {
                FrictionalLaw::Values values(rNode, nullptr, rProcessInfo);
                values.NormalPressure = Pressure;
                values.SlipNorm = Slip;
                values.Weight = 0.7;
                rLaw.CalculateThreshold(values);
                return values;
            };

            const auto values = threshold(pressure, slip);
            const double delta_pressure = 1.0e-5 * std::abs(pressure);
            const double delta_slip = 1.0e-5 * slip;
            const double fd_pressure = (threshold(pressure + delta_pressure, slip).Threshold - threshold(pressure - delta_pressure, slip).Threshold)/(2.0 * delta_pressure);
            const double fd_slip = (threshold(pressure, slip + delta_slip).Threshold - threshold(pressure, slip - delta_slip).Threshold)/(2.0 * delta_slip);

            // Relative to the magnitude of the derivative (absolute if it is zero)
            KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, fd_pressure, tolerance * (std::abs(fd_pressure) > 0.0 ? std::abs(fd_pressure) : 1.0));
            KRATOS_EXPECT_NEAR(values.DThresholdDSlipNorm, fd_slip, tolerance * (std::abs(fd_slip) > 0.0 ? std::abs(fd_slip) : 1.0));
        }
    }
}
} // namespace

/**
* Checks the threshold of the Coulomb law and where the friction coefficient is looked for
*/
KRATOS_TEST_CASE_IN_SUITE(CoulombFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main");
    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_properties = r_model_part.CreateNewProperties(1);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const CoulombFrictionalLaw law;
    FrictionalLaw::Values values(*p_node, p_properties.get(), r_process_info);
    values.NormalPressure = -10.0;

    // Nothing defined: frictionless
    law.CalculateThreshold(values);
    KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, 0.0);
    KRATOS_EXPECT_TRUE(law.IsFrictionless(*p_node, p_properties.get(), r_process_info));

    // Process info, properties and node, in increasing order of priority
    r_process_info.SetValue(FRICTION_COEFFICIENT, 0.1);
    law.CalculateThreshold(values);
    KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, 1.0);
    p_properties->SetValue(FRICTION_COEFFICIENT, 0.2);
    law.CalculateThreshold(values);
    KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, 2.0);
    p_node->SetValue(FRICTION_COEFFICIENT, 0.3);
    law.CalculateThreshold(values);
    KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, 3.0);
    KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDNormalPressure, -0.3);
    KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDSlipNorm, 0.0);
    KRATOS_EXPECT_FALSE(law.IsFrictionless(*p_node, p_properties.get(), r_process_info));
}

/**
* Checks the threshold of the Tresca law
*/
KRATOS_TEST_CASE_IN_SUITE(TrescaFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main");
    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const TrescaFrictionalLaw law;
    KRATOS_EXPECT_TRUE(law.IsFrictionless(*p_node, nullptr, r_process_info));
    p_node->SetValue(TRESCA_FRICTION_THRESHOLD, 5.0);
    KRATOS_EXPECT_FALSE(law.IsFrictionless(*p_node, nullptr, r_process_info));

    FrictionalLaw::Values values(*p_node, nullptr, r_process_info);
    for (const double pressure : {-1.0e6, -10.0}) {
        values.NormalPressure = pressure;
        law.CalculateThreshold(values);
        KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, 5.0);
        KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDNormalPressure, 0.0);
        KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDSlipNorm, 0.0);
    }
}

/**
* Checks the threshold of the Coulomb law with cohesion and maximum threshold
*/
KRATOS_TEST_CASE_IN_SUITE(CappedCoulombFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main");
    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const CappedCoulombFrictionalLaw law;
    FrictionalLaw::Values values(*p_node, nullptr, r_process_info);
    const auto check = [&](const double Pressure, const double Threshold, const double Derivative) {
        values.NormalPressure = Pressure;
        law.CalculateThreshold(values);
        KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, Threshold);
        KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDNormalPressure, Derivative);
        KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDSlipNorm, 0.0);
    };

    // There is friction with friction coefficient or cohesion, but always with a maximum threshold
    p_node->SetValue(TRESCA_FRICTION_THRESHOLD, 5.0);
    KRATOS_EXPECT_TRUE(law.IsFrictionless(*p_node, nullptr, r_process_info));
    p_node->SetValue(FRICTION_COHESION, 2.0);
    KRATOS_EXPECT_FALSE(law.IsFrictionless(*p_node, nullptr, r_process_info));
    check(-1.0e6, 2.0, 0.0);
    p_node->SetValue(FRICTION_COEFFICIENT, 0.1);
    p_node->SetValue(FRICTION_COHESION, 0.0);
    KRATOS_EXPECT_FALSE(law.IsFrictionless(*p_node, nullptr, r_process_info));
    check(-10.0, 1.0, -0.1); // As Coulomb
    p_node->SetValue(FRICTION_COHESION, 2.0);
    check(0.0, 2.0, -0.1);
    check(-10.0, 3.0, -0.1);
    check(-29.0, 4.9, -0.1);
    check(-31.0, 5.0, 0.0); // As Tresca
    check(-1.0e6, 5.0, 0.0);
    p_node->SetValue(TRESCA_FRICTION_THRESHOLD, 0.0);
    KRATOS_EXPECT_TRUE(law.IsFrictionless(*p_node, nullptr, r_process_info));
}

/**
* Checks the threshold of the Coulomb law with smooth maximum threshold
*/
KRATOS_TEST_CASE_IN_SUITE(SmoothCappedCoulombFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    const Node node(1, 0.0, 0.0, 0.0);
    Properties properties(1);
    const ProcessInfo process_info;
    const SmoothCappedCoulombFrictionalLaw law;
    FrictionalLaw::Values values(node, &properties, process_info);

    properties.SetValue(TRESCA_FRICTION_THRESHOLD, 5.0);
    KRATOS_EXPECT_TRUE(law.IsFrictionless(node, &properties, process_info));
    properties.SetValue(FRICTION_COEFFICIENT, 0.1);
    properties.SetValue(FRICTION_COHESION, 2.0);
    KRATOS_EXPECT_FALSE(law.IsFrictionless(node, &properties, process_info));

    // The cohesion plus the friction is the maximum threshold: s = 5 * tanh(1)
    values.NormalPressure = -30.0;
    law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 3.8079707797788244, 1.0e-12);
    KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, -0.1 * 0.41997434161402607, 1.0e-12);

    // With a big pressure it is Tresca, and with a big maximum threshold it is Coulomb with cohesion
    values.NormalPressure = -1.0e6;
    law.CalculateThreshold(values);
    KRATOS_EXPECT_DOUBLE_EQ(values.Threshold, 5.0);
    KRATOS_EXPECT_DOUBLE_EQ(values.DThresholdDNormalPressure, 0.0);
    properties.SetValue(TRESCA_FRICTION_THRESHOLD, 1.0e9);
    values.NormalPressure = -30.0;
    law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 5.0, 1.0e-9);
    KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, -0.1, 1.0e-9);
}

/**
* Checks the threshold of the power law
*/
KRATOS_TEST_CASE_IN_SUITE(PowerLawFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    const Node node(1, 0.0, 0.0, 0.0);
    Properties properties(1);
    const ProcessInfo process_info;
    const PowerLawFrictionalLaw law;
    FrictionalLaw::Values values(node, &properties, process_info);
    const auto check = [&](const double Pressure, const double Threshold, const double Derivative) {
        values.NormalPressure = Pressure;
        law.CalculateThreshold(values);
        KRATOS_EXPECT_NEAR(values.Threshold, Threshold, 1.0e-12);
        KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, Derivative, 1.0e-12);
    };

    KRATOS_EXPECT_TRUE(law.IsFrictionless(node, &properties, process_info));
    properties.SetValue(FRICTION_POWER_COEFFICIENT, 0.5);
    properties.SetValue(FRICTION_POWER_EXPONENT, 0.5);
    properties.SetValue(FRICTION_REFERENCE_PRESSURE, 4.0);
    KRATOS_EXPECT_FALSE(law.IsFrictionless(node, &properties, process_info));
    check(-100.0, 5.0, -0.025);
    check(-4.0, 1.0, -0.25);
    check(-2.0, 0.5, -0.25);
    check(0.0, 0.0, -0.25);

    // Coulomb
    properties.SetValue(FRICTION_POWER_EXPONENT, 1.0);
    check(-100.0, 50.0, -0.5);
    check(-1.0, 0.5, -0.5);
}

/**
* Checks the threshold of the law of Wanheim and Bay
*/
KRATOS_TEST_CASE_IN_SUITE(WanheimBayFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    const Node node(1, 0.0, 0.0, 0.0);
    Properties properties(1);
    const ProcessInfo process_info;
    const WanheimBayFrictionalLaw law;
    FrictionalLaw::Values values(node, &properties, process_info);
    const auto evaluate = [&](const double Pressure) {
        values.NormalPressure = Pressure;
        law.CalculateThreshold(values);
        return values;
    };

    KRATOS_EXPECT_TRUE(law.IsFrictionless(node, &properties, process_info));
    const double k = 100.0;
    properties.SetValue(FRICTION_SHEAR_YIELD_STRESS, k);

    for (const double m : {0.1, 0.5, 0.9, 1.0}) {
        properties.SetValue(FRICTION_FACTOR, m);
        KRATOS_EXPECT_FALSE(law.IsFrictionless(node, &properties, process_info));
        KRATOS_EXPECT_EQ(law.Check(properties, process_info), 0);

        // Proportional and constant regions
        const double mu = evaluate(-1.0e-3 * k).Threshold/(1.0e-3 * k);
        KRATOS_EXPECT_NEAR(evaluate(-0.5 * k).Threshold, 0.5 * mu * k, 1.0e-10);
        KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, - mu, 1.0e-12);
        KRATOS_EXPECT_NEAR(evaluate(-1.0e3 * k).Threshold, m * k, 1.0e-10);
        KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, 0.0, 1.0e-12);

        // The threshold and its derivative are continuous at the limit of proportionality (the derivative only if m < 1)
        const double limit = k * (1.0 - std::sqrt(1.0 - m))/mu;
        KRATOS_EXPECT_NEAR(evaluate(-limit * (1.0 + 1.0e-9)).Threshold, evaluate(-limit * (1.0 - 1.0e-9)).Threshold, 1.0e-6);
        if (m < 1.0) {
            KRATOS_EXPECT_NEAR(evaluate(-limit * (1.0 + 1.0e-9)).DThresholdDNormalPressure, - mu, 1.0e-6);
        }
        // With m = 1 the limit is (1 + pi/2) * k, which is about 1.5 times the yield stress (sqrt(3) * k)
        if (m == 1.0) {
            KRATOS_EXPECT_NEAR(limit, 2.5707963267948966 * k, 1.0e-6);
        }
    }

    properties.SetValue(FRICTION_FACTOR, 1.1);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.Check(properties, process_info), "FRICTION_FACTOR is bigger than one");
}

/**
* Checks the laws which depend on the slip velocity, with known points of their curves
*/
KRATOS_TEST_CASE_IN_SUITE(VelocityFrictionalLawsThreshold, KratosContactStructuralMechanicsFastSuite)
{
    const Node node(1, 0.0, 0.0, 0.0);
    Properties properties(1);
    ProcessInfo process_info;
    properties.SetValue(STATIC_FRICTION_COEFFICIENT, 0.4);
    properties.SetValue(DYNAMIC_FRICTION_COEFFICIENT, 0.2);
    properties.SetValue(FRICTION_DECAY_COEFFICIENT, 0.5);
    properties.SetValue(STRIBECK_VELOCITY, 2.0);

    // The velocity is 2: 0.6 = velocity * weight * time step
    FrictionalLaw::Values values(node, &properties, process_info);
    values.NormalPressure = -10.0;
    values.Weight = 3.0;
    values.SlipNorm = 0.6;
    const StaticDynamicCoulombFrictionalLaw static_dynamic_law;
    const StribeckFrictionalLaw stribeck_law;

    // The time step is needed
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(static_dynamic_law.CalculateThreshold(values), "DELTA_TIME is not positive");
    process_info.SetValue(DELTA_TIME, 0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(stribeck_law.CalculateThreshold(values), "DELTA_TIME is not positive");
    process_info.SetValue(DELTA_TIME, 0.1);

    static_dynamic_law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 2.0 + 2.0 * std::exp(-1.0), 1.0e-12);
    stribeck_law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 2.0 + 2.0 * std::exp(-1.0), 1.0e-12);
    properties.SetValue(VISCOUS_FRICTION_COEFFICIENT, 0.01);
    stribeck_law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 2.2 + 2.0 * std::exp(-1.0), 1.0e-12);

    // Without slip it is the static one, and with a big velocity the dynamic one
    values.SlipNorm = 0.0;
    static_dynamic_law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 4.0, 1.0e-12);
    stribeck_law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 4.0, 1.0e-12);
    values.SlipNorm = 1.0e3;
    static_dynamic_law.CalculateThreshold(values);
    KRATOS_EXPECT_NEAR(values.Threshold, 2.0, 1.0e-12);
}

/**
* Checks the laws with a state in the node: the result does not depend on the number of steps
*/
KRATOS_TEST_CASE_IN_SUITE(SlipWeakeningAndWearFrictionalLawsState, KratosContactStructuralMechanicsFastSuite)
{
    Properties properties(1);
    const ProcessInfo process_info;
    properties.SetValue(STATIC_FRICTION_COEFFICIENT, 0.4);
    properties.SetValue(DYNAMIC_FRICTION_COEFFICIENT, 0.2);
    properties.SetValue(FRICTION_CRITICAL_SLIP, 1.5);
    properties.SetValue(FRICTION_COEFFICIENT, 0.1);
    properties.SetValue(WORN_FRICTION_COEFFICIENT, 0.3);
    properties.SetValue(FRICTION_CRITICAL_WORK, 5.0);
    properties.SetValue(ARCHARD_WEAR_COEFFICIENT, 1.0e-3);
    const SlipWeakeningFrictionalLaw weakening_law;
    const WearCoulombFrictionalLaw wear_law;

    std::vector<double> frictional_works;
    for (const std::size_t number_of_steps : {1, 4, 1000}) {
        Node node(1, 0.0, 0.0, 0.0);
        FrictionalLaw::Values values(node, &properties, process_info);
        values.NormalPressure = -10.0;
        values.Weight = 2.0;
        values.SlipNorm = 2.0 * 3.0/number_of_steps; // The total slip is 3
        for (std::size_t i = 0; i < number_of_steps; ++i) {
            weakening_law.CalculateThreshold(values);
            weakening_law.CalculateThreshold(values); // The state does not change until the end of the step
            weakening_law.FinalizeNodeState(node, values);
        }
        KRATOS_EXPECT_NEAR(node.GetValue(ACCUMULATED_SLIP), 3.0, 1.0e-10);
        KRATOS_EXPECT_NEAR(values.Threshold, 2.0 + 2.0 * std::exp(-2.0), 1.0e-10);

        for (std::size_t i = 0; i < number_of_steps; ++i) {
            wear_law.CalculateThreshold(values);
            wear_law.FinalizeNodeState(node, values);
        }
        KRATOS_EXPECT_NEAR(node.GetValue(WEAR_DEPTH), 0.03, 1.0e-10); // Archard: k * p * s
        frictional_works.push_back(node.GetValue(FRICTIONAL_WORK));
    }

    // The solution of dW/ds = p * (mu_w + (mu_0 - mu_w) * exp(-W/W_c)). It is integrated with forward Euler
    KRATOS_EXPECT_NEAR(frictional_works[0], 3.0, 1.0e-10);
    const double exact_work = 5.0 * std::log((std::exp(3.0 * 3.0/5.0) * 0.1 + 0.2)/0.3);
    KRATOS_EXPECT_NEAR(frictional_works[2], exact_work, 1.0e-2);
    KRATOS_EXPECT_LT(std::abs(frictional_works[2] - exact_work), 0.02 * std::abs(frictional_works[1] - exact_work));
}

/**
* Checks the response of the rate and state law to a jump of the slip velocity
*/
KRATOS_TEST_CASE_IN_SUITE(RateAndStateFrictionalLawVelocityJump, KratosContactStructuralMechanicsFastSuite)
{
    const double mu = 0.6, a = 0.01, b = 0.015, reference_velocity = 1.0e-6, critical_slip = 1.0e-5;
    Node node(1, 0.0, 0.0, 0.0);
    Properties properties(1);
    ProcessInfo process_info;
    properties.SetValue(FRICTION_COEFFICIENT, mu);
    properties.SetValue(RATE_STATE_DIRECT_EFFECT, a);
    properties.SetValue(RATE_STATE_EVOLUTION_EFFECT, b);
    properties.SetValue(REFERENCE_SLIP_VELOCITY, reference_velocity);
    properties.SetValue(FRICTION_CRITICAL_SLIP, critical_slip);
    properties.SetValue(MINIMUM_SLIP_VELOCITY, 1.0e-12);
    const RateAndStateFrictionalLaw law;
    KRATOS_EXPECT_EQ(law.Check(properties, process_info), 0);

    // Slides a distance with a velocity, and returns the friction coefficient of the first and last steps
    const auto slide = [&](const double Velocity, const double Distance, const std::size_t NumberOfSteps) {
        FrictionalLaw::Values values(node, &properties, process_info);
        values.NormalPressure = -1.0;
        values.Weight = 0.5;
        process_info.SetValue(DELTA_TIME, Distance/(Velocity * NumberOfSteps));
        values.SlipNorm = 0.5 * Distance/NumberOfSteps;
        double first = 0.0;
        for (std::size_t i = 0; i < NumberOfSteps; ++i) {
            law.CalculateThreshold(values);
            if (i == 0) first = values.Threshold;
            law.FinalizeNodeState(node, values);
        }
        return std::make_pair(first, values.Threshold);
    };

    // At the reference velocity it is the reference friction coefficient
    KRATOS_EXPECT_NEAR(slide(reference_velocity, 20.0 * critical_slip, 100).second, mu, 1.0e-8);

    // The jump gives first the direct effect: a * ln(v/v0), and after a distance of some L the steady state: (a - b) * ln(v/v0)
    const auto jump = slide(10.0 * reference_velocity, 30.0 * critical_slip, 30000);
    KRATOS_EXPECT_NEAR(jump.first, mu + a * std::log(10.0), 1.0e-4);
    KRATOS_EXPECT_NEAR(jump.second, mu + (a - b) * std::log(10.0), 1.0e-8);
    KRATOS_EXPECT_NEAR(node.GetValue(RATE_STATE_VARIABLE), critical_slip/(10.0 * reference_velocity), 1.0e-6);

    // Without slip the contact ages: dtheta/dt = 1
    const double state = node.GetValue(RATE_STATE_VARIABLE);
    FrictionalLaw::Values values(node, &properties, process_info);
    process_info.SetValue(DELTA_TIME, 100.0);
    law.FinalizeNodeState(node, values);
    KRATOS_EXPECT_NEAR(node.GetValue(RATE_STATE_VARIABLE), state + 100.0, 1.0e-2);
}

/**
* Checks the thermal softening of the friction coefficient
*/
KRATOS_TEST_CASE_IN_SUITE(ThermalCoulombFrictionalLawThreshold, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    Properties properties(1);
    const ProcessInfo process_info;
    const ThermalCoulombFrictionalLaw law;
    properties.SetValue(FRICTION_COEFFICIENT, 0.4);
    properties.SetValue(FRICTION_REFERENCE_TEMPERATURE, 20.0);
    properties.SetValue(FRICTION_LIMIT_TEMPERATURE, 220.0);
    properties.SetValue(FRICTION_TEMPERATURE_EXPONENT, 2.0);
    KRATOS_EXPECT_EQ(law.Check(properties, process_info), 0);

    const std::vector<std::pair<double, double>> points({{0.0, 0.4}, {20.0, 0.4}, {120.0, 0.3}, {220.0, 0.0}, {500.0, 0.0}});
    for (const auto& r_point : points) {
        p_node->FastGetSolutionStepValue(TEMPERATURE) = r_point.first;
        FrictionalLaw::Values values(*p_node, &properties, process_info);
        values.NormalPressure = -10.0;
        law.CalculateThreshold(values);
        KRATOS_EXPECT_NEAR(values.Threshold, 10.0 * r_point.second, 1.0e-12);
        KRATOS_EXPECT_NEAR(values.DThresholdDNormalPressure, - r_point.second, 1.0e-12);
    }

    properties.SetValue(FRICTION_LIMIT_TEMPERATURE, 10.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.Check(properties, process_info), "must be bigger than FRICTION_REFERENCE_TEMPERATURE");
}

/**
* Checks the threshold obtained from a condition
*/
KRATOS_TEST_CASE_IN_SUITE(FrictionalLawGetThresholdValue, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main");
    auto p_node_1 = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_node_2 = r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto p_properties = r_model_part.CreateNewProperties(1);
    p_properties->SetValue(FRICTION_COEFFICIENT, 0.5);
    p_properties->SetValue(TRESCA_FRICTION_THRESHOLD, 7.0);
    p_node_1->SetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE, -4.0);

    auto p_geometry = Kratos::make_shared<Line2D2<Node>>(p_node_1, p_node_2);
    const PairedCondition condition(1, p_geometry, p_properties, p_geometry);

    KRATOS_EXPECT_DOUBLE_EQ(CoulombFrictionalLaw().GetFrictionCoefficient(*p_node_1, condition, r_model_part.GetProcessInfo()), 0.5);
    KRATOS_EXPECT_DOUBLE_EQ(CoulombFrictionalLaw().GetThresholdValue(*p_node_1, condition, r_model_part.GetProcessInfo()), 2.0);
    KRATOS_EXPECT_DOUBLE_EQ(TrescaFrictionalLaw().GetThresholdValue(*p_node_1, condition, r_model_part.GetProcessInfo()), 7.0);
}

/**
* Checks the derivatives of the laws, including a law defined only for the tests with derivative with respect to the slip
*/
KRATOS_TEST_CASE_IN_SUITE(FrictionalLawDerivatives, KratosContactStructuralMechanicsFastSuite)
{
    Model this_model;
    ModelPart& r_model_part = this_model.CreateModelPart("Main");
    auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    p_node->SetValue(FRICTION_COEFFICIENT, 0.35);
    p_node->SetValue(TRESCA_FRICTION_THRESHOLD, 42.0);
    p_node->SetValue(FRICTION_COHESION, 1.5);
    p_node->SetValue(FRICTION_POWER_COEFFICIENT, 0.8);
    p_node->SetValue(FRICTION_POWER_EXPONENT, 0.7);
    p_node->SetValue(FRICTION_REFERENCE_PRESSURE, 1.0);
    p_node->SetValue(FRICTION_FACTOR, 0.6);
    p_node->SetValue(FRICTION_SHEAR_YIELD_STRESS, 5.0);
    p_node->SetValue(STATIC_FRICTION_COEFFICIENT, 0.4);
    p_node->SetValue(DYNAMIC_FRICTION_COEFFICIENT, 0.25);
    p_node->SetValue(FRICTION_DECAY_COEFFICIENT, 0.7);
    p_node->SetValue(FRICTION_CRITICAL_SLIP, 1.4);
    p_node->SetValue(STRIBECK_VELOCITY, 1.1);
    p_node->SetValue(VISCOUS_FRICTION_COEFFICIENT, 0.05);
    p_node->SetValue(RATE_STATE_DIRECT_EFFECT, 0.02);
    p_node->SetValue(RATE_STATE_EVOLUTION_EFFECT, 0.03);
    p_node->SetValue(REFERENCE_SLIP_VELOCITY, 0.1);
    p_node->SetValue(MINIMUM_SLIP_VELOCITY, 1.0e-3);
    p_node->SetValue(WORN_FRICTION_COEFFICIENT, 0.5);
    p_node->SetValue(FRICTION_CRITICAL_WORK, 2.0);
    p_node->SetValue(FRICTION_REFERENCE_TEMPERATURE, 20.0);
    p_node->SetValue(FRICTION_LIMIT_TEMPERATURE, 220.0);
    p_node->SetValue(FRICTION_TEMPERATURE_EXPONENT, 2.0);
    p_node->SetValue(ACCUMULATED_SLIP, 0.2);
    p_node->SetValue(RATE_STATE_VARIABLE, 3.0);
    p_node->SetValue(FRICTIONAL_WORK, 1.0);
    p_node->SetValue(TEMPERATURE, 100.0);
    r_model_part.GetProcessInfo().SetValue(DELTA_TIME, 0.8);

    CheckFrictionalLawDerivatives(CoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(TrescaFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(CappedCoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(PowerLawFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(WanheimBayFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(StaticDynamicCoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(SlipWeakeningFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(StribeckFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(RateAndStateFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(WearCoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(ThermalCoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    p_node->SetValue(TRESCA_FRICTION_THRESHOLD, 1.0e4); // The derivative has to be measurable with all the pressures
    CheckFrictionalLawDerivatives(SmoothCappedCoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(SlipWeakeningTestFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
}

/**
* Checks the Check method of the laws
*/
KRATOS_TEST_CASE_IN_SUITE(FrictionalLawCheck, KratosContactStructuralMechanicsFastSuite)
{
    const CoulombFrictionalLaw coulomb_law;
    const TrescaFrictionalLaw tresca_law;
    const CappedCoulombFrictionalLaw capped_law;
    ProcessInfo process_info;
    Properties properties(1);

    KRATOS_EXPECT_EQ(coulomb_law.Check(properties, process_info), 0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(tresca_law.Check(properties, process_info), "TRESCA_FRICTION_THRESHOLD is not defined");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(capped_law.Check(properties, process_info), "is not defined");

    properties.SetValue(FRICTION_COEFFICIENT, 0.3);
    properties.SetValue(TRESCA_FRICTION_THRESHOLD, 10.0);
    KRATOS_EXPECT_EQ(coulomb_law.Check(properties, process_info), 0);
    KRATOS_EXPECT_EQ(tresca_law.Check(properties, process_info), 0);
    KRATOS_EXPECT_EQ(capped_law.Check(properties, process_info), 0);

    properties.SetValue(TRESCA_FRICTION_THRESHOLD, 0.0);
    KRATOS_EXPECT_EQ(tresca_law.Check(properties, process_info), 0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(capped_law.Check(properties, process_info), "must be positive");
    properties.SetValue(FRICTION_COHESION, -1.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(capped_law.Check(properties, process_info), "FRICTION_COHESION is negative");

    properties.SetValue(FRICTION_COEFFICIENT, -0.3);
    properties.SetValue(TRESCA_FRICTION_THRESHOLD, -10.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(coulomb_law.Check(properties, process_info), "FRICTION_COEFFICIENT is negative");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(tresca_law.Check(properties, process_info), "TRESCA_FRICTION_THRESHOLD is negative");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(capped_law.Check(properties, process_info), "FRICTION_COEFFICIENT is negative");
}

/**
* Checks the registration of the laws, creating them by name
*/
KRATOS_TEST_CASE_IN_SUITE(FrictionalLawRegistration, KratosContactStructuralMechanicsFastSuite)
{
    const ProcessInfo process_info;
    for (const std::string name : {"CoulombFrictionalLaw", "TrescaFrictionalLaw", "CappedCoulombFrictionalLaw", "SmoothCappedCoulombFrictionalLaw", "PowerLawFrictionalLaw", "WanheimBayFrictionalLaw", "StaticDynamicCoulombFrictionalLaw", "SlipWeakeningFrictionalLaw", "StribeckFrictionalLaw", "RateAndStateFrictionalLaw", "WearCoulombFrictionalLaw", "ThermalCoulombFrictionalLaw"}) {
        KRATOS_EXPECT_TRUE(KratosComponents<FrictionalLaw>::Has(name));
        const auto& r_prototype = KratosComponents<FrictionalLaw>::Get(name);
        const auto p_law = r_prototype.Clone();
        KRATOS_EXPECT_EQ(p_law->Info(), name);
        KRATOS_EXPECT_TRUE(typeid(*p_law) == typeid(r_prototype));
        KRATOS_EXPECT_NE(p_law.get(), &r_prototype);

        // All the laws declare their parameters, which are mandatory or zero by default
        KRATOS_EXPECT_FALSE(p_law->GetParameterVariables().empty());
        Properties properties(1);
        for (const auto* p_variable : p_law->GetParameterVariables()) properties.SetValue(*p_variable, 0.5);
        if (properties.Has(FRICTION_LIMIT_TEMPERATURE)) properties.SetValue(FRICTION_LIMIT_TEMPERATURE, 1.0);
        KRATOS_EXPECT_EQ(p_law->Check(properties, process_info), 0);

        // The registered name is the one of the serializer
        properties.SetValue(FRICTIONAL_LAW, p_law);
        StreamSerializer serializer;
        serializer.save("properties", properties);
        Properties loaded_properties;
        serializer.load("properties", loaded_properties);
        KRATOS_EXPECT_EQ(loaded_properties.GetValue(FRICTIONAL_LAW)->Info(), name);
    }

    // A third law only needs a class and its registration
    const SlipWeakeningTestFrictionalLaw test_law;
    KratosComponents<FrictionalLaw>::Add("SlipWeakeningTestFrictionalLaw", test_law);
    KRATOS_EXPECT_EQ(KratosComponents<FrictionalLaw>::Get("SlipWeakeningTestFrictionalLaw").Clone()->Info(), "SlipWeakeningTestFrictionalLaw");
    KratosComponents<FrictionalLaw>::Remove("SlipWeakeningTestFrictionalLaw");
}

/**
* Checks the serialization of the laws, as value of the properties
*/
KRATOS_TEST_CASE_IN_SUITE(FrictionalLawSerialization, KratosContactStructuralMechanicsFastSuite)
{
    Properties coulomb_properties(1), tresca_properties(2), capped_properties(3);
    coulomb_properties.SetValue(FRICTIONAL_LAW, Kratos::make_shared<CoulombFrictionalLaw>());
    tresca_properties.SetValue(FRICTIONAL_LAW, Kratos::make_shared<TrescaFrictionalLaw>());
    tresca_properties.SetValue(TRESCA_FRICTION_THRESHOLD, 3.0);
    capped_properties.SetValue(FRICTIONAL_LAW, Kratos::make_shared<CappedCoulombFrictionalLaw>());
    capped_properties.SetValue(FRICTION_COHESION, 4.0);

    StreamSerializer serializer;
    serializer.save("coulomb", coulomb_properties);
    serializer.save("tresca", tresca_properties);
    serializer.save("capped", capped_properties);

    Properties loaded_coulomb_properties, loaded_tresca_properties, loaded_capped_properties;
    serializer.load("coulomb", loaded_coulomb_properties);
    serializer.load("tresca", loaded_tresca_properties);
    serializer.load("capped", loaded_capped_properties);

    KRATOS_EXPECT_EQ(loaded_coulomb_properties.GetValue(FRICTIONAL_LAW)->Info(), "CoulombFrictionalLaw");
    KRATOS_EXPECT_EQ(loaded_tresca_properties.GetValue(FRICTIONAL_LAW)->Info(), "TrescaFrictionalLaw");
    KRATOS_EXPECT_DOUBLE_EQ(loaded_tresca_properties.GetValue(TRESCA_FRICTION_THRESHOLD), 3.0);
    KRATOS_EXPECT_EQ(loaded_capped_properties.GetValue(FRICTIONAL_LAW)->Info(), "CappedCoulombFrictionalLaw");
    KRATOS_EXPECT_DOUBLE_EQ(loaded_capped_properties.GetValue(FRICTION_COHESION), 4.0);
}

} // namespace Kratos::Testing
