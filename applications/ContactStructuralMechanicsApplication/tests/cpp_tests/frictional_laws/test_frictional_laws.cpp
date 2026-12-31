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
        if (m < 1.0) KRATOS_EXPECT_NEAR(evaluate(-limit * (1.0 + 1.0e-9)).DThresholdDNormalPressure, - mu, 1.0e-6);
        // With m = 1 the limit is (1 + pi/2) * k, which is about 1.5 times the yield stress (sqrt(3) * k)
        if (m == 1.0) KRATOS_EXPECT_NEAR(limit, 2.5707963267948966 * k, 1.0e-6);
    }

    properties.SetValue(FRICTION_FACTOR, 1.1);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(law.Check(properties, process_info), "FRICTION_FACTOR is bigger than one");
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

    CheckFrictionalLawDerivatives(CoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(TrescaFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(CappedCoulombFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(PowerLawFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
    CheckFrictionalLawDerivatives(WanheimBayFrictionalLaw(), *p_node, r_model_part.GetProcessInfo());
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
    for (const std::string name : {"CoulombFrictionalLaw", "TrescaFrictionalLaw", "CappedCoulombFrictionalLaw", "SmoothCappedCoulombFrictionalLaw", "PowerLawFrictionalLaw", "WanheimBayFrictionalLaw"}) {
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
