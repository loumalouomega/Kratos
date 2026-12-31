// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Philipp Bucher (https://github.com/philbucher)
//


// System includes
#include <string>
#include <vector>
#include <numeric>

// External includes

// Project includes
#include "structural_mechanics_fast_suite.h"
#include "containers/model.h"
#include "includes/variables.h"
#include "includes/debug_helpers.h"
#include "structural_mechanics_application_variables.h"
#include "custom_constitutive/linear_plane_strain.h"
#include "custom_constitutive/reissner_mindlin_shell_elastic_constitutive_law.h"


namespace Kratos {
namespace Testing {
namespace {

void CreateShellTestModelPart(std::string const& rElementName, ModelPart& rModelPart)
{
    KRATOS_TRY;
    ProcessInfo& r_process_info = rModelPart.GetProcessInfo();
    const Element& r_elem = KratosComponents<Element>::Get(rElementName);
    r_process_info[DOMAIN_SIZE] = 3;
    rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
    rModelPart.AddNodalSolutionStepVariable(ROTATION);
    rModelPart.AddNodalSolutionStepVariable(VELOCITY);
    rModelPart.AddNodalSolutionStepVariable(ACCELERATION);
    rModelPart.AddNodalSolutionStepVariable(DENSITY);
    rModelPart.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);
    rModelPart.AddNodalSolutionStepVariable(THICKNESS);

    Matrix coordinates;
    r_elem.GetGeometry().PointsLocalCoordinates(coordinates);
    for (std::size_t i = 0; i < r_elem.GetGeometry().PointsNumber(); ++i) {
        rModelPart.CreateNewNode(i + 1, coordinates(i, 0), coordinates(i, 1), 0.0);
    }

    std::vector<ModelPart::IndexType> node_ids(r_elem.GetGeometry().PointsNumber());
    for (std::size_t i = 0; i < r_elem.GetGeometry().PointsNumber(); ++i) {
        node_ids.at(i) = i + 1;
    }

    auto p_prop = rModelPart.CreateNewProperties(1);
    rModelPart.CreateNewElement(rElementName, 1, node_ids, p_prop);
    rModelPart.SetBufferSize(2);

    for (auto& r_node : rModelPart.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
        r_node.AddDof(DISPLACEMENT_Z);
        r_node.AddDof(ROTATION_X);
        r_node.AddDof(ROTATION_Y);
        r_node.AddDof(ROTATION_Z);
    }
    if (rElementName == "MITCThickShellElement3D4N" || rElementName.starts_with("CSDSG3")) {
        (*p_prop)[CONSTITUTIVE_LAW] = ReissnerMindlinShellElasticConstitutiveLaw::Pointer(new ReissnerMindlinShellElasticConstitutiveLaw());
    } else {
        (*p_prop)[CONSTITUTIVE_LAW] = LinearPlaneStrain::Pointer(new LinearPlaneStrain());
    }
    (*p_prop)[DENSITY] = 1000.0;
    (*p_prop)[YOUNG_MODULUS] = 1400000.0;
    (*p_prop)[THICKNESS] = 0.1;
    (*p_prop)[POISSON_RATIO] = 0.3;
    (*p_prop)[RAYLEIGH_ALPHA] = 0.02;
    (*p_prop)[RAYLEIGH_BETA] = 0.03;

    rModelPart.GetElement(1).Initialize(r_process_info);
    rModelPart.GetElement(1).Check(r_process_info);
    rModelPart.GetElement(1).InitializeSolutionStep(r_process_info);
    rModelPart.GetElement(1).InitializeNonLinearIteration(r_process_info);

    KRATOS_CATCH("CreateShellTestModelPart");
}

void ConductShellDampingMatrixTest(std::string const& rElementName, const Matrix& rRefMatrix)
{
    KRATOS_TRY;

    Model current_model;
    ModelPart& test_model_part = current_model.CreateModelPart("test");
    CreateShellTestModelPart(rElementName, test_model_part);
    auto p_elem = test_model_part.pGetElement(1);
    auto& r_process_info = test_model_part.GetProcessInfo();
    r_process_info[COMPUTE_LUMPED_MASS_MATRIX] = true;

    Matrix lhs;
    p_elem->CalculateDampingMatrix(lhs, r_process_info);

    // for writing the reference values
    // int counter = 0;
    // std::cout << std::endl<< std::endl << "    ";
    // for (int i=0;i<rRefMatrix.size1();++i) {
    //     for (int j=0;j<rRefMatrix.size2();++j) {
    //         const double val = lhs(i,j);
    //         if (std::abs(val) > 1e-10) {
    //             std::cout << std::setprecision(13) << "ref_damping_matrix("<<i<<","<<j<< ")=" << val << "; ";
    //             if (++counter%3 == 0) { std::cout << std::endl << "    "; }
    //         }
    //     }
    // }

    KRATOS_EXPECT_MATRIX_NEAR(lhs, rRefMatrix, 1e-8);

    KRATOS_CATCH("ConductShellDampingMatrixTest");
}

void ConductShellMassMatrixTest(std::string const& rElementName, const Matrix& rRefMatrix, const bool ComputeLumpedMassMatrix)
{
    KRATOS_TRY;

    Model current_model;
    ModelPart& test_model_part = current_model.CreateModelPart("test");
    CreateShellTestModelPart(rElementName, test_model_part);
    auto p_elem = test_model_part.pGetElement(1);
    auto& r_process_info = test_model_part.GetProcessInfo();
    r_process_info[COMPUTE_LUMPED_MASS_MATRIX] = ComputeLumpedMassMatrix;

    Matrix lhs;
    p_elem->CalculateMassMatrix(lhs, r_process_info);

    // for writing the reference values
    // int counter = 0;
    // std::cout << std::endl<< std::endl << "    ";
    // for (int i=0;i<rRefMatrix.size1();++i) {
    //     for (int j=0;j<rRefMatrix.size2();++j) {
    //         const double val = lhs(i,j);
    //         if (std::abs(val) > 1e-10) {
    //             std::cout << std::setprecision(13) << "ref_mass_matrix("<<i<<","<<j<< ")=" << val << "; ";
    //             if (++counter%3 == 0) { std::cout << std::endl << "    "; }
    //         }
    //     }
    // }

    KRATOS_EXPECT_MATRIX_NEAR(lhs, rRefMatrix, 1e-8);

    KRATOS_CATCH("ConductShellMassMatrixTest");
}

}

KRATOS_TEST_CASE_IN_SUITE(ShellElementCorotational_3N_LumpedMassMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_mass_matrix(18, 18);
    ref_mass_matrix = ZeroMatrix(18,18);
    const double ref_val = 16.6666666666666666666666;
    for (std::size_t i=0; i<3; ++i) {
        std::size_t idx = i*6;
        ref_mass_matrix(idx, idx) = ref_val;
        ref_mass_matrix(idx+1, idx+1) = ref_val;
        ref_mass_matrix(idx+2, idx+2) = ref_val;
    }

    ConductShellMassMatrixTest("ShellThickElementCorotational3D3N", ref_mass_matrix, true);
    ConductShellMassMatrixTest("ShellThinElementCorotational3D3N", ref_mass_matrix, true);
}

KRATOS_TEST_CASE_IN_SUITE(ShellElementCorotational_4N_LumpedMassMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_mass_matrix(24, 24);
    ref_mass_matrix = ZeroMatrix(24,24);
    const double ref_val = 100;
    for (std::size_t i=0; i<4; ++i) {
        std::size_t idx = i*6;
        ref_mass_matrix(idx, idx) = ref_val;
        ref_mass_matrix(idx+1, idx+1) = ref_val;
        ref_mass_matrix(idx+2, idx+2) = ref_val;
    }

    ConductShellMassMatrixTest("MITCThickShellElement3D4N", ref_mass_matrix, true);
    ConductShellMassMatrixTest("ShellThinElementCorotational3D4N", ref_mass_matrix, true);
}

KRATOS_TEST_CASE_IN_SUITE(ShellElementCorotational_3N_ConsistentMassMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_mass_matrix(18, 18);
    ref_mass_matrix = ZeroMatrix(18,18);

    ref_mass_matrix(0,0)=8.333333333333; ref_mass_matrix(0,6)=4.166666666667; ref_mass_matrix(0,12)=4.166666666667;
    ref_mass_matrix(1,1)=8.333333333333; ref_mass_matrix(1,7)=4.166666666667; ref_mass_matrix(1,13)=4.166666666667;
    ref_mass_matrix(2,2)=8.333333333333; ref_mass_matrix(2,8)=4.166666666667; ref_mass_matrix(2,14)=4.166666666667;
    ref_mass_matrix(3,3)=0.006944444444444; ref_mass_matrix(3,9)=0.003472222222222; ref_mass_matrix(3,15)=0.003472222222222;
    ref_mass_matrix(4,4)=0.006944444444444; ref_mass_matrix(4,10)=0.003472222222222; ref_mass_matrix(4,16)=0.003472222222222;
    ref_mass_matrix(5,5)=0.006944444444444; ref_mass_matrix(5,11)=0.003472222222222; ref_mass_matrix(5,17)=0.003472222222222;
    ref_mass_matrix(6,0)=4.166666666667; ref_mass_matrix(6,6)=8.333333333333; ref_mass_matrix(6,12)=4.166666666667;
    ref_mass_matrix(7,1)=4.166666666667; ref_mass_matrix(7,7)=8.333333333333; ref_mass_matrix(7,13)=4.166666666667;
    ref_mass_matrix(8,2)=4.166666666667; ref_mass_matrix(8,8)=8.333333333333; ref_mass_matrix(8,14)=4.166666666667;
    ref_mass_matrix(9,3)=0.003472222222222; ref_mass_matrix(9,9)=0.006944444444444; ref_mass_matrix(9,15)=0.003472222222222;
    ref_mass_matrix(10,4)=0.003472222222222; ref_mass_matrix(10,10)=0.006944444444444; ref_mass_matrix(10,16)=0.003472222222222;
    ref_mass_matrix(11,5)=0.003472222222222; ref_mass_matrix(11,11)=0.006944444444444; ref_mass_matrix(11,17)=0.003472222222222;
    ref_mass_matrix(12,0)=4.166666666667; ref_mass_matrix(12,6)=4.166666666667; ref_mass_matrix(12,12)=8.333333333333;
    ref_mass_matrix(13,1)=4.166666666667; ref_mass_matrix(13,7)=4.166666666667; ref_mass_matrix(13,13)=8.333333333333;
    ref_mass_matrix(14,2)=4.166666666667; ref_mass_matrix(14,8)=4.166666666667; ref_mass_matrix(14,14)=8.333333333333;
    ref_mass_matrix(15,3)=0.003472222222222; ref_mass_matrix(15,9)=0.003472222222222; ref_mass_matrix(15,15)=0.006944444444444;
    ref_mass_matrix(16,4)=0.003472222222222; ref_mass_matrix(16,10)=0.003472222222222; ref_mass_matrix(16,16)=0.006944444444444;
    ref_mass_matrix(17,5)=0.003472222222222; ref_mass_matrix(17,11)=0.003472222222222; ref_mass_matrix(17,17)=0.006944444444444;

    ConductShellMassMatrixTest("ShellThickElementCorotational3D3N", ref_mass_matrix, false);
    ConductShellMassMatrixTest("ShellThinElementCorotational3D3N", ref_mass_matrix, false);
}

KRATOS_TEST_CASE_IN_SUITE(ShellElementCorotational_4N_ConsistentMassMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_mass_matrix(24, 24);
    ref_mass_matrix = ZeroMatrix(24,24);

    ref_mass_matrix(0,0)=44.44444444444; ref_mass_matrix(0,6)=22.22222222222; ref_mass_matrix(0,12)=11.11111111111;
    ref_mass_matrix(0,18)=22.22222222222; ref_mass_matrix(1,1)=44.44444444444; ref_mass_matrix(1,7)=22.22222222222;
    ref_mass_matrix(1,13)=11.11111111111; ref_mass_matrix(1,19)=22.22222222222; ref_mass_matrix(2,2)=44.44444444444;
    ref_mass_matrix(2,8)=22.22222222222; ref_mass_matrix(2,14)=11.11111111111; ref_mass_matrix(2,20)=22.22222222222;
    ref_mass_matrix(3,3)=0.03703703703704; ref_mass_matrix(3,9)=0.01851851851852; ref_mass_matrix(3,15)=0.009259259259259;
    ref_mass_matrix(3,21)=0.01851851851852; ref_mass_matrix(4,4)=0.03703703703704; ref_mass_matrix(4,10)=0.01851851851852;
    ref_mass_matrix(4,16)=0.009259259259259; ref_mass_matrix(4,22)=0.01851851851852; ref_mass_matrix(5,5)=0.03703703703704;
    ref_mass_matrix(5,11)=0.01851851851852; ref_mass_matrix(5,17)=0.009259259259259; ref_mass_matrix(5,23)=0.01851851851852;
    ref_mass_matrix(6,0)=22.22222222222; ref_mass_matrix(6,6)=44.44444444444; ref_mass_matrix(6,12)=22.22222222222;
    ref_mass_matrix(6,18)=11.11111111111; ref_mass_matrix(7,1)=22.22222222222; ref_mass_matrix(7,7)=44.44444444444;
    ref_mass_matrix(7,13)=22.22222222222; ref_mass_matrix(7,19)=11.11111111111; ref_mass_matrix(8,2)=22.22222222222;
    ref_mass_matrix(8,8)=44.44444444444; ref_mass_matrix(8,14)=22.22222222222; ref_mass_matrix(8,20)=11.11111111111;
    ref_mass_matrix(9,3)=0.01851851851852; ref_mass_matrix(9,9)=0.03703703703704; ref_mass_matrix(9,15)=0.01851851851852;
    ref_mass_matrix(9,21)=0.009259259259259; ref_mass_matrix(10,4)=0.01851851851852; ref_mass_matrix(10,10)=0.03703703703704;
    ref_mass_matrix(10,16)=0.01851851851852; ref_mass_matrix(10,22)=0.009259259259259; ref_mass_matrix(11,5)=0.01851851851852;
    ref_mass_matrix(11,11)=0.03703703703704; ref_mass_matrix(11,17)=0.01851851851852; ref_mass_matrix(11,23)=0.009259259259259;
    ref_mass_matrix(12,0)=11.11111111111; ref_mass_matrix(12,6)=22.22222222222; ref_mass_matrix(12,12)=44.44444444444;
    ref_mass_matrix(12,18)=22.22222222222; ref_mass_matrix(13,1)=11.11111111111; ref_mass_matrix(13,7)=22.22222222222;
    ref_mass_matrix(13,13)=44.44444444444; ref_mass_matrix(13,19)=22.22222222222; ref_mass_matrix(14,2)=11.11111111111;
    ref_mass_matrix(14,8)=22.22222222222; ref_mass_matrix(14,14)=44.44444444444; ref_mass_matrix(14,20)=22.22222222222;
    ref_mass_matrix(15,3)=0.009259259259259; ref_mass_matrix(15,9)=0.01851851851852; ref_mass_matrix(15,15)=0.03703703703704;
    ref_mass_matrix(15,21)=0.01851851851852; ref_mass_matrix(16,4)=0.009259259259259; ref_mass_matrix(16,10)=0.01851851851852;
    ref_mass_matrix(16,16)=0.03703703703704; ref_mass_matrix(16,22)=0.01851851851852; ref_mass_matrix(17,5)=0.009259259259259;
    ref_mass_matrix(17,11)=0.01851851851852; ref_mass_matrix(17,17)=0.03703703703704; ref_mass_matrix(17,23)=0.01851851851852;
    ref_mass_matrix(18,0)=22.22222222222; ref_mass_matrix(18,6)=11.11111111111; ref_mass_matrix(18,12)=22.22222222222;
    ref_mass_matrix(18,18)=44.44444444444; ref_mass_matrix(19,1)=22.22222222222; ref_mass_matrix(19,7)=11.11111111111;
    ref_mass_matrix(19,13)=22.22222222222; ref_mass_matrix(19,19)=44.44444444444; ref_mass_matrix(20,2)=22.22222222222;
    ref_mass_matrix(20,8)=11.11111111111; ref_mass_matrix(20,14)=22.22222222222; ref_mass_matrix(20,20)=44.44444444444;
    ref_mass_matrix(21,3)=0.01851851851852; ref_mass_matrix(21,9)=0.009259259259259; ref_mass_matrix(21,15)=0.01851851851852;
    ref_mass_matrix(21,21)=0.03703703703704; ref_mass_matrix(22,4)=0.01851851851852; ref_mass_matrix(22,10)=0.009259259259259;
    ref_mass_matrix(22,16)=0.01851851851852; ref_mass_matrix(22,22)=0.03703703703704; ref_mass_matrix(23,5)=0.01851851851852;
    ref_mass_matrix(23,11)=0.009259259259259; ref_mass_matrix(23,17)=0.01851851851852; ref_mass_matrix(23,23)=0.03703703703704;

    ConductShellMassMatrixTest("MITCThickShellElement3D4N", ref_mass_matrix, false);
    ConductShellMassMatrixTest("ShellThinElementCorotational3D4N", ref_mass_matrix, false);
}

KRATOS_TEST_CASE_IN_SUITE(ShellThickElementCorotational3D3N_DampingMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_damping_matrix(18, 18);
    ref_damping_matrix = ZeroMatrix(18,18);

    ref_damping_matrix(0,0)=3637.677406812; ref_damping_matrix(0,1)=2016.502080368; ref_damping_matrix(0,2)=-0.002727320768932;
    ref_damping_matrix(0,5)=-1.818216573204; ref_damping_matrix(0,6)=-2826.923076923; ref_damping_matrix(0,7)=-804.9649831734;
    ref_damping_matrix(0,11)=-1.818216573204; ref_damping_matrix(0,12)=-810.4196322112; ref_damping_matrix(0,13)=-1211.538461538;
    ref_damping_matrix(0,17)=-1.818216573204; ref_damping_matrix(1,0)=2016.502080368; ref_damping_matrix(1,1)=3637.677406812;
    ref_damping_matrix(1,2)=0.002727320768932; ref_damping_matrix(1,5)=1.818216573203; ref_damping_matrix(1,6)=-1211.538461538;
    ref_damping_matrix(1,7)=-810.4196322112; ref_damping_matrix(1,11)=1.818216573203; ref_damping_matrix(1,12)=-804.9649831734;
    ref_damping_matrix(1,13)=-2826.923076923; ref_damping_matrix(1,17)=1.818216573203; ref_damping_matrix(2,0)=-0.002727320768932;
    ref_damping_matrix(2,1)=0.002727320768932; ref_damping_matrix(2,2)=64.43590016185; ref_damping_matrix(2,3)=16.02564102564;
    ref_damping_matrix(2,4)=-16.02564102564; ref_damping_matrix(2,5)=0.001817304966422; ref_damping_matrix(2,7)=-0.002725957108889;
    ref_damping_matrix(2,8)=-32.05128205128; ref_damping_matrix(2,10)=-16.02564102564; ref_damping_matrix(2,11)=0.001817304966422;
    ref_damping_matrix(2,12)=0.002725957108889; ref_damping_matrix(2,14)=-32.05128205128; ref_damping_matrix(2,15)=16.02564102564;
    ref_damping_matrix(2,17)=0.001817304966422; ref_damping_matrix(3,2)=16.02564102564; ref_damping_matrix(3,3)=11.04166666667;
    ref_damping_matrix(3,4)=-1.682692307692; ref_damping_matrix(3,9)=-0.6730769230769; ref_damping_matrix(3,10)=1.009615384615;
    ref_damping_matrix(3,14)=-16.02564102564; ref_damping_matrix(3,15)=5.657051282051; ref_damping_matrix(3,16)=0.6730769230769;
    ref_damping_matrix(4,2)=-16.02564102564; ref_damping_matrix(4,3)=-1.682692307692; ref_damping_matrix(4,4)=11.04166666667;
    ref_damping_matrix(4,8)=16.02564102564; ref_damping_matrix(4,9)=0.6730769230769; ref_damping_matrix(4,10)=5.657051282051;
    ref_damping_matrix(4,15)=1.009615384615; ref_damping_matrix(4,16)=-0.6730769230769; ref_damping_matrix(5,0)=-1.818216573204;
    ref_damping_matrix(5,1)=1.818216573203; ref_damping_matrix(5,2)=0.001817304966422; ref_damping_matrix(5,5)=3.634615384615;
    ref_damping_matrix(5,7)=-1.817307465144; ref_damping_matrix(5,12)=1.817307465144; ref_damping_matrix(6,0)=-2826.923076923;
    ref_damping_matrix(6,1)=-1211.538461538; ref_damping_matrix(6,6)=2827.256410256; ref_damping_matrix(6,13)=1211.538461538;
    ref_damping_matrix(7,0)=-804.9649831734; ref_damping_matrix(7,1)=-810.4196322112; ref_damping_matrix(7,2)=-0.002725957108889;
    ref_damping_matrix(7,5)=-1.817307465144; ref_damping_matrix(7,7)=810.7516018826; ref_damping_matrix(7,11)=-1.817307465144;
    ref_damping_matrix(7,12)=804.9663468353; ref_damping_matrix(7,17)=-1.817307465144; ref_damping_matrix(8,2)=-32.05128205128;
    ref_damping_matrix(8,4)=16.02564102564; ref_damping_matrix(8,8)=32.38461538462; ref_damping_matrix(8,10)=16.02564102564;
    ref_damping_matrix(9,3)=-0.6730769230769; ref_damping_matrix(9,4)=0.6730769230769; ref_damping_matrix(9,9)=0.6730769230769;
    ref_damping_matrix(9,16)=-0.6730769230769; ref_damping_matrix(10,2)=-16.02564102564; ref_damping_matrix(10,3)=1.009615384615;
    ref_damping_matrix(10,4)=5.657051282051; ref_damping_matrix(10,8)=16.02564102564; ref_damping_matrix(10,10)=10.36858974359;
    ref_damping_matrix(10,15)=-1.009615384615; ref_damping_matrix(11,0)=-1.818216573204; ref_damping_matrix(11,1)=1.818216573203;
    ref_damping_matrix(11,2)=0.001817304966422; ref_damping_matrix(11,7)=-1.817307465144; ref_damping_matrix(11,11)=3.634615384615;
    ref_damping_matrix(11,12)=1.817307465144; ref_damping_matrix(12,0)=-810.4196322112; ref_damping_matrix(12,1)=-804.9649831734;
    ref_damping_matrix(12,2)=0.002725957108889; ref_damping_matrix(12,5)=1.817307465144; ref_damping_matrix(12,7)=804.9663468353;
    ref_damping_matrix(12,11)=1.817307465144; ref_damping_matrix(12,12)=810.7516018826; ref_damping_matrix(12,17)=1.817307465144;
    ref_damping_matrix(13,0)=-1211.538461538; ref_damping_matrix(13,1)=-2826.923076923; ref_damping_matrix(13,6)=1211.538461538;
    ref_damping_matrix(13,13)=2827.256410256; ref_damping_matrix(14,2)=-32.05128205128; ref_damping_matrix(14,3)=-16.02564102564;
    ref_damping_matrix(14,14)=32.38461538462; ref_damping_matrix(14,15)=-16.02564102564; ref_damping_matrix(15,2)=16.02564102564;
    ref_damping_matrix(15,3)=5.657051282051; ref_damping_matrix(15,4)=1.009615384615; ref_damping_matrix(15,10)=-1.009615384615;
    ref_damping_matrix(15,14)=-16.02564102564; ref_damping_matrix(15,15)=10.36858974359; ref_damping_matrix(16,3)=0.6730769230769;
    ref_damping_matrix(16,4)=-0.6730769230769; ref_damping_matrix(16,9)=-0.6730769230769; ref_damping_matrix(16,16)=0.6730769230769;
    ref_damping_matrix(17,0)=-1.818216573204; ref_damping_matrix(17,1)=1.818216573203; ref_damping_matrix(17,2)=0.001817304966422;
    ref_damping_matrix(17,7)=-1.817307465144; ref_damping_matrix(17,12)=1.817307465144; ref_damping_matrix(17,17)=3.634615384615;

    ConductShellDampingMatrixTest("ShellThickElementCorotational3D3N", ref_damping_matrix);
}

KRATOS_TEST_CASE_IN_SUITE(ShellThinElementCorotational3D3N_DampingMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_damping_matrix(18, 18);
    ref_damping_matrix = ZeroMatrix(18,18);

    ref_damping_matrix(0,0)=4203.324786325; ref_damping_matrix(0,1)=1450.854700855; ref_damping_matrix(0,5)=-957.264957265;
    ref_damping_matrix(0,6)=-2826.923076923; ref_damping_matrix(0,7)=-239.3162393162; ref_damping_matrix(0,11)=818.9102564103;
    ref_damping_matrix(0,12)=-1376.068376068; ref_damping_matrix(0,13)=-1211.538461538; ref_damping_matrix(0,17)=-998.3974358974;
    ref_damping_matrix(1,0)=1450.854700855; ref_damping_matrix(1,1)=4203.324786325; ref_damping_matrix(1,5)=957.264957265;
    ref_damping_matrix(1,6)=-1211.538461538; ref_damping_matrix(1,7)=-1376.068376068; ref_damping_matrix(1,11)=998.3974358974;
    ref_damping_matrix(1,12)=-239.3162393162; ref_damping_matrix(1,13)=-2826.923076923; ref_damping_matrix(1,17)=-818.9102564103;
    ref_damping_matrix(2,2)=46.77564102564; ref_damping_matrix(2,3)=8.918269230769; ref_damping_matrix(2,4)=-8.918269230769;
    ref_damping_matrix(2,8)=-23.22115384615; ref_damping_matrix(2,9)=2.692307692308; ref_damping_matrix(2,10)=-11.61057692308;
    ref_damping_matrix(2,14)=-23.22115384615; ref_damping_matrix(2,15)=11.61057692308; ref_damping_matrix(2,16)=-2.692307692308;
    ref_damping_matrix(3,2)=8.918269230769; ref_damping_matrix(3,3)=6.225961538462; ref_damping_matrix(3,4)=-1.598557692308;
    ref_damping_matrix(3,8)=0.4206730769231; ref_damping_matrix(3,9)=0.7992788461538; ref_damping_matrix(3,10)=1.219951923077;
    ref_damping_matrix(3,14)=-9.338942307692; ref_damping_matrix(3,15)=2.313701923077; ref_damping_matrix(3,16)=0.7992788461538;
    ref_damping_matrix(4,2)=-8.918269230769; ref_damping_matrix(4,3)=-1.598557692308; ref_damping_matrix(4,4)=6.225961538462;
    ref_damping_matrix(4,8)=9.338942307692; ref_damping_matrix(4,9)=0.7992788461538; ref_damping_matrix(4,10)=2.313701923077;
    ref_damping_matrix(4,14)=-0.4206730769231; ref_damping_matrix(4,15)=1.219951923077; ref_damping_matrix(4,16)=0.7992788461538;
    ref_damping_matrix(5,0)=-957.264957265; ref_damping_matrix(5,1)=957.264957265; ref_damping_matrix(5,5)=822.6495726496;
    ref_damping_matrix(5,6)=403.8461538462; ref_damping_matrix(5,7)=-553.4188034188; ref_damping_matrix(5,11)=142.094017094;
    ref_damping_matrix(5,12)=553.4188034188; ref_damping_matrix(5,13)=-403.8461538462; ref_damping_matrix(5,17)=142.094017094;
    ref_damping_matrix(6,0)=-2826.923076923; ref_damping_matrix(6,1)=-1211.538461538; ref_damping_matrix(6,5)=403.8461538462;
    ref_damping_matrix(6,6)=2827.256410256; ref_damping_matrix(6,11)=-706.7307692308; ref_damping_matrix(6,13)=1211.538461538;
    ref_damping_matrix(6,17)=302.8846153846; ref_damping_matrix(7,0)=-239.3162393162; ref_damping_matrix(7,1)=-1376.068376068;
    ref_damping_matrix(7,5)=-553.4188034188; ref_damping_matrix(7,7)=1376.401709402; ref_damping_matrix(7,11)=-695.5128205128;
    ref_damping_matrix(7,12)=239.3162393162; ref_damping_matrix(7,17)=112.1794871795; ref_damping_matrix(8,2)=-23.22115384615;
    ref_damping_matrix(8,3)=0.4206730769231; ref_damping_matrix(8,4)=9.338942307692; ref_damping_matrix(8,8)=26.07852564103;
    ref_damping_matrix(8,9)=2.1875; ref_damping_matrix(8,10)=11.52644230769; ref_damping_matrix(8,14)=-2.524038461538;
    ref_damping_matrix(8,15)=-0.08413461538462; ref_damping_matrix(8,16)=4.879807692308; ref_damping_matrix(9,2)=2.692307692308;
    ref_damping_matrix(9,3)=0.7992788461538; ref_damping_matrix(9,4)=0.7992788461538; ref_damping_matrix(9,8)=2.1875;
    ref_damping_matrix(9,9)=2.313701923077; ref_damping_matrix(9,10)=0.4206730769231; ref_damping_matrix(9,14)=-4.879807692308;
    ref_damping_matrix(9,15)=1.766826923077; ref_damping_matrix(9,16)=0.9675480769231; ref_damping_matrix(10,2)=-11.61057692308;
    ref_damping_matrix(10,3)=1.219951923077; ref_damping_matrix(10,4)=2.313701923077; ref_damping_matrix(10,8)=11.52644230769;
    ref_damping_matrix(10,9)=0.4206730769231; ref_damping_matrix(10,10)=7.445913461538; ref_damping_matrix(10,14)=0.08413461538462;
    ref_damping_matrix(10,15)=-1.724759615385; ref_damping_matrix(10,16)=1.766826923077; ref_damping_matrix(11,0)=818.9102564103;
    ref_damping_matrix(11,1)=998.3974358974; ref_damping_matrix(11,5)=142.094017094; ref_damping_matrix(11,6)=-706.7307692308;
    ref_damping_matrix(11,7)=-695.5128205128; ref_damping_matrix(11,11)=580.5288461538; ref_damping_matrix(11,12)=-112.1794871795;
    ref_damping_matrix(11,13)=-302.8846153846; ref_damping_matrix(11,17)=-139.2895299145; ref_damping_matrix(12,0)=-1376.068376068;
    ref_damping_matrix(12,1)=-239.3162393162; ref_damping_matrix(12,5)=553.4188034188; ref_damping_matrix(12,7)=239.3162393162;
    ref_damping_matrix(12,11)=-112.1794871795; ref_damping_matrix(12,12)=1376.401709402; ref_damping_matrix(12,17)=695.5128205128;
    ref_damping_matrix(13,0)=-1211.538461538; ref_damping_matrix(13,1)=-2826.923076923; ref_damping_matrix(13,5)=-403.8461538462;
    ref_damping_matrix(13,6)=1211.538461538; ref_damping_matrix(13,11)=-302.8846153846; ref_damping_matrix(13,13)=2827.256410256;
    ref_damping_matrix(13,17)=706.7307692308; ref_damping_matrix(14,2)=-23.22115384615; ref_damping_matrix(14,3)=-9.338942307692;
    ref_damping_matrix(14,4)=-0.4206730769231; ref_damping_matrix(14,8)=-2.524038461538; ref_damping_matrix(14,9)=-4.879807692308;
    ref_damping_matrix(14,10)=0.08413461538462; ref_damping_matrix(14,14)=26.07852564103; ref_damping_matrix(14,15)=-11.52644230769;
    ref_damping_matrix(14,16)=-2.1875; ref_damping_matrix(15,2)=11.61057692308; ref_damping_matrix(15,3)=2.313701923077;
    ref_damping_matrix(15,4)=1.219951923077; ref_damping_matrix(15,8)=-0.08413461538462; ref_damping_matrix(15,9)=1.766826923077;
    ref_damping_matrix(15,10)=-1.724759615385; ref_damping_matrix(15,14)=-11.52644230769; ref_damping_matrix(15,15)=7.445913461538;
    ref_damping_matrix(15,16)=0.4206730769231; ref_damping_matrix(16,2)=-2.692307692308; ref_damping_matrix(16,3)=0.7992788461538;
    ref_damping_matrix(16,4)=0.7992788461538; ref_damping_matrix(16,8)=4.879807692308; ref_damping_matrix(16,9)=0.9675480769231;
    ref_damping_matrix(16,10)=1.766826923077; ref_damping_matrix(16,14)=-2.1875; ref_damping_matrix(16,15)=0.4206730769231;
    ref_damping_matrix(16,16)=2.313701923077; ref_damping_matrix(17,0)=-998.3974358974; ref_damping_matrix(17,1)=-818.9102564103;
    ref_damping_matrix(17,5)=142.094017094; ref_damping_matrix(17,6)=302.8846153846; ref_damping_matrix(17,7)=112.1794871795;
    ref_damping_matrix(17,11)=-139.2895299145; ref_damping_matrix(17,12)=695.5128205128; ref_damping_matrix(17,13)=706.7307692308;
    ref_damping_matrix(17,17)=580.5288461538;

    ConductShellDampingMatrixTest("ShellThinElementCorotational3D3N", ref_damping_matrix);
}


KRATOS_TEST_CASE_IN_SUITE(MITCThickShellCorotationalElement3D4N_DampingMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_damping_matrix(24, 24);
    ref_damping_matrix = ZeroMatrix(24,24);

ref_damping_matrix(0,0)=1923.1538461538; ref_damping_matrix(0,1)=739.9038461538; ref_damping_matrix(0,5)=-26.9230769231;
    ref_damping_matrix(0,6)=-1093.2692307692; ref_damping_matrix(0,7)=-47.5961538462; ref_damping_matrix(0,11)=-13.4615384615;
    ref_damping_matrix(0,12)=-1214.4230769231; ref_damping_matrix(0,13)=-739.9038461538; ref_damping_matrix(0,17)=-13.4615384615;
    ref_damping_matrix(0,18)=386.5384615385; ref_damping_matrix(0,19)=47.5961538462; ref_damping_matrix(0,23)=-26.9230769231;

    ref_damping_matrix(1,0)=739.9038461538; ref_damping_matrix(1,1)=1923.1538461538; ref_damping_matrix(1,5)=26.9230769231;
    ref_damping_matrix(1,6)=47.5961538462; ref_damping_matrix(1,7)=386.5384615385; ref_damping_matrix(1,11)=26.9230769231;
    ref_damping_matrix(1,12)=-739.9038461538; ref_damping_matrix(1,13)=-1214.4230769231; ref_damping_matrix(1,17)=13.4615384615;
    ref_damping_matrix(1,18)=-47.5961538462; ref_damping_matrix(1,19)=-1093.2692307692; ref_damping_matrix(1,23)=13.4615384615;

    ref_damping_matrix(2,2)=23.8886804253; ref_damping_matrix(2,3)=10.9443402126; ref_damping_matrix(2,4)=-10.9443402126;
    ref_damping_matrix(2,8)=-5.4721701063; ref_damping_matrix(2,9)=5.4721701063; ref_damping_matrix(2,10)=-10.9443402126;
    ref_damping_matrix(2,14)=-10.9443402126; ref_damping_matrix(2,15)=5.4721701063; ref_damping_matrix(2,16)=-5.4721701063;
    ref_damping_matrix(2,20)=-5.4721701063; ref_damping_matrix(2,21)=10.9443402126; ref_damping_matrix(2,22)=-5.4721701063;

    ref_damping_matrix(3,2)=10.9443402126; ref_damping_matrix(3,3)=12.6751094434; ref_damping_matrix(3,4)=-0.625;
    ref_damping_matrix(3,8)=5.4721701063; ref_damping_matrix(3,9)=5.6644777986; ref_damping_matrix(3,10)=-0.0480769231;
    ref_damping_matrix(3,14)=-5.4721701063; ref_damping_matrix(3,15)=4.6067854909; ref_damping_matrix(3,16)=0.625;
    ref_damping_matrix(3,20)=-10.9443402126; ref_damping_matrix(3,21)=9.8866479049; ref_damping_matrix(3,22)=0.0480769231;

    ref_damping_matrix(4,2)=-10.9443402126; ref_damping_matrix(4,3)=-0.625; ref_damping_matrix(4,4)=12.6751094434;
    ref_damping_matrix(4,8)=10.9443402126; ref_damping_matrix(4,9)=0.0480769231; ref_damping_matrix(4,10)=9.8866479049;
    ref_damping_matrix(4,14)=5.4721701063; ref_damping_matrix(4,15)=0.625; ref_damping_matrix(4,16)=4.6067854909;
    ref_damping_matrix(4,20)=-5.4721701063; ref_damping_matrix(4,21)=-0.0480769231; ref_damping_matrix(4,22)=5.6644777986;

    ref_damping_matrix(5,0)=-26.9230769231; ref_damping_matrix(5,1)=26.9230769231; ref_damping_matrix(5,5)=71.7948717949;
    ref_damping_matrix(5,6)=-13.4615384615; ref_damping_matrix(5,7)=-26.9230769231; ref_damping_matrix(5,11)=35.8974358974;
    ref_damping_matrix(5,12)=13.4615384615; ref_damping_matrix(5,13)=-13.4615384615; ref_damping_matrix(5,17)=17.9487179487;
    ref_damping_matrix(5,18)=26.9230769231; ref_damping_matrix(5,19)=13.4615384615; ref_damping_matrix(5,23)=35.8974358974;

    ref_damping_matrix(6,0)=-1093.2692307692; ref_damping_matrix(6,1)=47.5961538462; ref_damping_matrix(6,5)=-13.4615384615;
    ref_damping_matrix(6,6)=1923.1538461538; ref_damping_matrix(6,7)=-739.9038461538; ref_damping_matrix(6,11)=-26.9230769231;
    ref_damping_matrix(6,12)=386.5384615385; ref_damping_matrix(6,13)=-47.5961538462; ref_damping_matrix(6,17)=-26.9230769231;
    ref_damping_matrix(6,18)=-1214.4230769231; ref_damping_matrix(6,19)=739.9038461538; ref_damping_matrix(6,23)=-13.4615384615;

    ref_damping_matrix(7,0)=-47.5961538462; ref_damping_matrix(7,1)=386.5384615385; ref_damping_matrix(7,5)=-26.9230769231;
    ref_damping_matrix(7,6)=-739.9038461538; ref_damping_matrix(7,7)=1923.1538461538; ref_damping_matrix(7,11)=-26.9230769231;
    ref_damping_matrix(7,12)=47.5961538462; ref_damping_matrix(7,13)=-1093.2692307692; ref_damping_matrix(7,17)=-13.4615384615;
    ref_damping_matrix(7,18)=739.9038461538; ref_damping_matrix(7,19)=-1214.4230769231; ref_damping_matrix(7,23)=-13.4615384615;

    ref_damping_matrix(8,2)=-5.4721701063; ref_damping_matrix(8,3)=5.4721701063; ref_damping_matrix(8,4)=10.9443402126;
    ref_damping_matrix(8,8)=23.8886804253; ref_damping_matrix(8,9)=10.9443402126; ref_damping_matrix(8,10)=10.9443402126;
    ref_damping_matrix(8,14)=-5.4721701063; ref_damping_matrix(8,15)=10.9443402126; ref_damping_matrix(8,16)=5.4721701063;
    ref_damping_matrix(8,20)=-10.9443402126; ref_damping_matrix(8,21)=5.4721701063; ref_damping_matrix(8,22)=5.4721701063;

    ref_damping_matrix(9,2)=5.4721701063; ref_damping_matrix(9,3)=5.6644777986; ref_damping_matrix(9,4)=0.0480769231;
    ref_damping_matrix(9,8)=10.9443402126; ref_damping_matrix(9,9)=12.6751094434; ref_damping_matrix(9,10)=0.625;
    ref_damping_matrix(9,14)=-10.9443402126; ref_damping_matrix(9,15)=9.8866479049; ref_damping_matrix(9,16)=-0.0480769231;
    ref_damping_matrix(9,20)=-5.4721701063; ref_damping_matrix(9,21)=4.6067854909; ref_damping_matrix(9,22)=-0.625;

    ref_damping_matrix(10,2)=-10.9443402126; ref_damping_matrix(10,3)=-0.0480769231; ref_damping_matrix(10,4)=9.8866479049;
    ref_damping_matrix(10,8)=10.9443402126; ref_damping_matrix(10,9)=0.625; ref_damping_matrix(10,10)=12.6751094434;
    ref_damping_matrix(10,14)=5.4721701063; ref_damping_matrix(10,15)=0.0480769231; ref_damping_matrix(10,16)=5.6644777986;
    ref_damping_matrix(10,20)=-5.4721701063; ref_damping_matrix(10,21)=-0.625; ref_damping_matrix(10,22)=4.6067854909;

    ref_damping_matrix(11,0)=-13.4615384615; ref_damping_matrix(11,1)=26.9230769231; ref_damping_matrix(11,5)=35.8974358974;
    ref_damping_matrix(11,6)=-26.9230769231; ref_damping_matrix(11,7)=-26.9230769231; ref_damping_matrix(11,11)=71.7948717949;
    ref_damping_matrix(11,12)=26.9230769231; ref_damping_matrix(11,13)=-13.4615384615; ref_damping_matrix(11,17)=35.8974358974;
    ref_damping_matrix(11,18)=13.4615384615; ref_damping_matrix(11,19)=13.4615384615; ref_damping_matrix(11,23)=17.9487179487;

    ref_damping_matrix(12,0)=-1214.4230769231; ref_damping_matrix(12,1)=-739.9038461538; ref_damping_matrix(12,5)=13.4615384615;
    ref_damping_matrix(12,6)=386.5384615385; ref_damping_matrix(12,7)=47.5961538462; ref_damping_matrix(12,11)=26.9230769231;
    ref_damping_matrix(12,12)=1923.1538461538; ref_damping_matrix(12,13)=739.9038461538; ref_damping_matrix(12,17)=26.9230769231;
    ref_damping_matrix(12,18)=-1093.2692307692; ref_damping_matrix(12,19)=-47.5961538462; ref_damping_matrix(12,23)=13.4615384615;

    ref_damping_matrix(13,0)=-739.9038461538; ref_damping_matrix(13,1)=-1214.4230769231; ref_damping_matrix(13,5)=-13.4615384615;
    ref_damping_matrix(13,6)=-47.5961538462; ref_damping_matrix(13,7)=-1093.2692307692; ref_damping_matrix(13,11)=-13.4615384615;
    ref_damping_matrix(13,12)=739.9038461538; ref_damping_matrix(13,13)=1923.1538461538; ref_damping_matrix(13,17)=-26.9230769231;
    ref_damping_matrix(13,18)=47.5961538462; ref_damping_matrix(13,19)=386.5384615385; ref_damping_matrix(13,23)=-26.9230769231;

    ref_damping_matrix(14,2)=-10.9443402126; ref_damping_matrix(14,3)=-5.4721701063; ref_damping_matrix(14,4)=5.4721701063;
    ref_damping_matrix(14,8)=-5.4721701063; ref_damping_matrix(14,9)=-10.9443402126; ref_damping_matrix(14,10)=5.4721701063;
    ref_damping_matrix(14,14)=23.8886804253; ref_damping_matrix(14,15)=-10.9443402126; ref_damping_matrix(14,16)=10.9443402126;
    ref_damping_matrix(14,20)=-5.4721701063; ref_damping_matrix(14,21)=-5.4721701063; ref_damping_matrix(14,22)=10.9443402126;

    ref_damping_matrix(15,2)=5.4721701063; ref_damping_matrix(15,3)=4.6067854909; ref_damping_matrix(15,4)=0.625;
    ref_damping_matrix(15,8)=10.9443402126; ref_damping_matrix(15,9)=9.8866479049; ref_damping_matrix(15,10)=0.0480769231;
    ref_damping_matrix(15,14)=-10.9443402126; ref_damping_matrix(15,15)=12.6751094434; ref_damping_matrix(15,16)=-0.625;
    ref_damping_matrix(15,20)=-5.4721701063; ref_damping_matrix(15,21)=5.6644777986; ref_damping_matrix(15,22)=-0.0480769231;

    ref_damping_matrix(16,2)=-5.4721701063; ref_damping_matrix(16,3)=0.625; ref_damping_matrix(16,4)=4.6067854909;
    ref_damping_matrix(16,8)=5.4721701063; ref_damping_matrix(16,9)=-0.0480769231; ref_damping_matrix(16,10)=5.6644777986;
    ref_damping_matrix(16,14)=10.9443402126; ref_damping_matrix(16,15)=-0.625; ref_damping_matrix(16,16)=12.6751094434;
    ref_damping_matrix(16,20)=-10.9443402126; ref_damping_matrix(16,21)=0.0480769231; ref_damping_matrix(16,22)=9.8866479049;

    ref_damping_matrix(17,0)=-13.4615384615; ref_damping_matrix(17,1)=13.4615384615; ref_damping_matrix(17,5)=17.9487179487;
    ref_damping_matrix(17,6)=-26.9230769231; ref_damping_matrix(17,7)=-13.4615384615; ref_damping_matrix(17,11)=35.8974358974;
    ref_damping_matrix(17,12)=26.9230769231; ref_damping_matrix(17,13)=-26.9230769231; ref_damping_matrix(17,17)=71.7948717949;
    ref_damping_matrix(17,18)=13.4615384615; ref_damping_matrix(17,19)=26.9230769231; ref_damping_matrix(17,23)=35.8974358974;

    ref_damping_matrix(18,0)=386.5384615385; ref_damping_matrix(18,1)=-47.5961538462; ref_damping_matrix(18,5)=26.9230769231;
    ref_damping_matrix(18,6)=-1214.4230769231; ref_damping_matrix(18,7)=739.9038461538; ref_damping_matrix(18,11)=13.4615384615;
    ref_damping_matrix(18,12)=-1093.2692307692; ref_damping_matrix(18,13)=47.5961538462; ref_damping_matrix(18,17)=13.4615384615;
    ref_damping_matrix(18,18)=1923.1538461538; ref_damping_matrix(18,19)=-739.9038461538; ref_damping_matrix(18,23)=26.9230769231;

    ref_damping_matrix(19,0)=47.5961538462; ref_damping_matrix(19,1)=-1093.2692307692; ref_damping_matrix(19,5)=13.4615384615;
    ref_damping_matrix(19,6)=739.9038461538; ref_damping_matrix(19,7)=-1214.4230769231; ref_damping_matrix(19,11)=13.4615384615;
    ref_damping_matrix(19,12)=-47.5961538462; ref_damping_matrix(19,13)=386.5384615385; ref_damping_matrix(19,17)=26.9230769231;
    ref_damping_matrix(19,18)=-739.9038461538; ref_damping_matrix(19,19)=1923.1538461538; ref_damping_matrix(19,23)=26.9230769231;

    ref_damping_matrix(20,2)=-5.4721701063; ref_damping_matrix(20,3)=-10.9443402126; ref_damping_matrix(20,4)=-5.4721701063;
    ref_damping_matrix(20,8)=-10.9443402126; ref_damping_matrix(20,9)=-5.4721701063; ref_damping_matrix(20,10)=-5.4721701063;
    ref_damping_matrix(20,14)=-5.4721701063; ref_damping_matrix(20,15)=-5.4721701063; ref_damping_matrix(20,16)=-10.9443402126;
    ref_damping_matrix(20,20)=23.8886804253; ref_damping_matrix(20,21)=-10.9443402126; ref_damping_matrix(20,22)=-10.9443402126;

    ref_damping_matrix(21,2)=10.9443402126; ref_damping_matrix(21,3)=9.8866479049; ref_damping_matrix(21,4)=-0.0480769231;
    ref_damping_matrix(21,8)=5.4721701063; ref_damping_matrix(21,9)=4.6067854909; ref_damping_matrix(21,10)=-0.625;
    ref_damping_matrix(21,14)=-5.4721701063; ref_damping_matrix(21,15)=5.6644777986; ref_damping_matrix(21,16)=0.0480769231;
    ref_damping_matrix(21,20)=-10.9443402126; ref_damping_matrix(21,21)=12.6751094434; ref_damping_matrix(21,22)=0.625;

    ref_damping_matrix(22,2)=-5.4721701063; ref_damping_matrix(22,3)=0.0480769231; ref_damping_matrix(22,4)=5.6644777986;
    ref_damping_matrix(22,8)=5.4721701063; ref_damping_matrix(22,9)=-0.625; ref_damping_matrix(22,10)=4.6067854909;
    ref_damping_matrix(22,14)=10.9443402126; ref_damping_matrix(22,15)=-0.0480769231; ref_damping_matrix(22,16)=9.8866479049;
    ref_damping_matrix(22,20)=-10.9443402126; ref_damping_matrix(22,21)=0.625; ref_damping_matrix(22,22)=12.6751094434;

    ref_damping_matrix(23,0)=-26.9230769231; ref_damping_matrix(23,1)=13.4615384615; ref_damping_matrix(23,5)=35.8974358974;
    ref_damping_matrix(23,6)=-13.4615384615; ref_damping_matrix(23,7)=-13.4615384615; ref_damping_matrix(23,11)=17.9487179487;
    ref_damping_matrix(23,12)=13.4615384615; ref_damping_matrix(23,13)=-26.9230769231; ref_damping_matrix(23,17)=35.8974358974;
    ref_damping_matrix(23,18)=26.9230769231; ref_damping_matrix(23,19)=26.9230769231; ref_damping_matrix(23,23)=71.7948717949;

    ConductShellDampingMatrixTest("MITCThickShellElement3D4N", ref_damping_matrix);
}

KRATOS_TEST_CASE_IN_SUITE(ShellThinElementCorotational3D4N_DampingMatrix, KratosStructuralMechanicsFastSuite)
{
    Matrix ref_damping_matrix(24, 24);
    ref_damping_matrix = ZeroMatrix(24,24);

    ref_damping_matrix(0,0)=2138.346153846; ref_damping_matrix(0,1)=908.6538461538; ref_damping_matrix(0,5)=-759.2307692308;
    ref_damping_matrix(0,6)=-1126.730769231; ref_damping_matrix(0,7)=302.8846153846; ref_damping_matrix(0,11)=355.3846153846;
    ref_damping_matrix(0,12)=-1700.192307692; ref_damping_matrix(0,13)=-908.6538461538; ref_damping_matrix(0,17)=-452.3076923077;
    ref_damping_matrix(0,18)=690.5769230769; ref_damping_matrix(0,19)=-302.8846153846; ref_damping_matrix(0,23)=48.46153846154;
    ref_damping_matrix(1,0)=908.6538461538; ref_damping_matrix(1,1)=2138.346153846; ref_damping_matrix(1,5)=759.2307692308;
    ref_damping_matrix(1,6)=-302.8846153846; ref_damping_matrix(1,7)=690.5769230769; ref_damping_matrix(1,11)=-48.46153846154;
    ref_damping_matrix(1,12)=-908.6538461538; ref_damping_matrix(1,13)=-1700.192307692; ref_damping_matrix(1,17)=452.3076923077;
    ref_damping_matrix(1,18)=302.8846153846; ref_damping_matrix(1,19)=-1126.730769231; ref_damping_matrix(1,23)=-355.3846153846;
    ref_damping_matrix(2,2)=13.77884615385; ref_damping_matrix(2,3)=5.721153846154; ref_damping_matrix(2,4)=-5.721153846154;
    ref_damping_matrix(2,8)=-4.711538461538; ref_damping_matrix(2,9)=1.346153846154; ref_damping_matrix(2,10)=-4.711538461538;
    ref_damping_matrix(2,14)=-2.355769230769; ref_damping_matrix(2,15)=2.355769230769; ref_damping_matrix(2,16)=-2.355769230769;
    ref_damping_matrix(2,20)=-4.711538461538; ref_damping_matrix(2,21)=4.711538461538; ref_damping_matrix(2,22)=-1.346153846154;
    ref_damping_matrix(3,2)=5.721153846154; ref_damping_matrix(3,3)=6.394230769231; ref_damping_matrix(3,4)=-2.019230769231;
    ref_damping_matrix(3,8)=1.346153846154; ref_damping_matrix(3,9)=3.028846153846; ref_damping_matrix(3,14)=-2.355769230769;
    ref_damping_matrix(3,15)=1.682692307692; ref_damping_matrix(3,20)=-4.711538461538; ref_damping_matrix(3,21)=3.028846153846;
    ref_damping_matrix(4,2)=-5.721153846154; ref_damping_matrix(4,3)=-2.019230769231; ref_damping_matrix(4,4)=6.394230769231;
    ref_damping_matrix(4,8)=4.711538461538; ref_damping_matrix(4,10)=3.028846153846; ref_damping_matrix(4,14)=2.355769230769;
    ref_damping_matrix(4,16)=1.682692307692; ref_damping_matrix(4,20)=-1.346153846154; ref_damping_matrix(4,22)=3.028846153846;
    ref_damping_matrix(5,0)=-759.2307692308; ref_damping_matrix(5,1)=759.2307692308; ref_damping_matrix(5,5)=1233.076923077;
    ref_damping_matrix(5,6)=355.3846153846; ref_damping_matrix(5,7)=48.46153846154; ref_damping_matrix(5,12)=452.3076923077;
    ref_damping_matrix(5,13)=-452.3076923077; ref_damping_matrix(5,17)=382.3076923077; ref_damping_matrix(5,18)=-48.46153846154;
    ref_damping_matrix(5,19)=-355.3846153846; ref_damping_matrix(6,0)=-1126.730769231; ref_damping_matrix(6,1)=-302.8846153846;
    ref_damping_matrix(6,5)=355.3846153846; ref_damping_matrix(6,6)=2138.346153846; ref_damping_matrix(6,7)=-908.6538461538;
    ref_damping_matrix(6,11)=-759.2307692308; ref_damping_matrix(6,12)=690.5769230769; ref_damping_matrix(6,13)=302.8846153846;
    ref_damping_matrix(6,17)=48.46153846154; ref_damping_matrix(6,18)=-1700.192307692; ref_damping_matrix(6,19)=908.6538461538;
    ref_damping_matrix(6,23)=-452.3076923077; ref_damping_matrix(7,0)=302.8846153846; ref_damping_matrix(7,1)=690.5769230769;
    ref_damping_matrix(7,5)=48.46153846154; ref_damping_matrix(7,6)=-908.6538461538; ref_damping_matrix(7,7)=2138.346153846;
    ref_damping_matrix(7,11)=-759.2307692308; ref_damping_matrix(7,12)=-302.8846153846; ref_damping_matrix(7,13)=-1126.730769231;
    ref_damping_matrix(7,17)=355.3846153846; ref_damping_matrix(7,18)=908.6538461538; ref_damping_matrix(7,19)=-1700.192307692;
    ref_damping_matrix(7,23)=-452.3076923077; ref_damping_matrix(8,2)=-4.711538461538; ref_damping_matrix(8,3)=1.346153846154;
    ref_damping_matrix(8,4)=4.711538461538; ref_damping_matrix(8,8)=13.77884615385; ref_damping_matrix(8,9)=5.721153846154;
    ref_damping_matrix(8,10)=5.721153846154; ref_damping_matrix(8,14)=-4.711538461538; ref_damping_matrix(8,15)=4.711538461538;
    ref_damping_matrix(8,16)=1.346153846154; ref_damping_matrix(8,20)=-2.355769230769; ref_damping_matrix(8,21)=2.355769230769;
    ref_damping_matrix(8,22)=2.355769230769; ref_damping_matrix(9,2)=1.346153846154; ref_damping_matrix(9,3)=3.028846153846;
    ref_damping_matrix(9,8)=5.721153846154; ref_damping_matrix(9,9)=6.394230769231; ref_damping_matrix(9,10)=2.019230769231;
    ref_damping_matrix(9,14)=-4.711538461538; ref_damping_matrix(9,15)=3.028846153846; ref_damping_matrix(9,20)=-2.355769230769;
    ref_damping_matrix(9,21)=1.682692307692; ref_damping_matrix(10,2)=-4.711538461538; ref_damping_matrix(10,4)=3.028846153846;
    ref_damping_matrix(10,8)=5.721153846154; ref_damping_matrix(10,9)=2.019230769231; ref_damping_matrix(10,10)=6.394230769231;
    ref_damping_matrix(10,14)=1.346153846154; ref_damping_matrix(10,16)=3.028846153846; ref_damping_matrix(10,20)=-2.355769230769;
    ref_damping_matrix(10,22)=1.682692307692; ref_damping_matrix(11,0)=355.3846153846; ref_damping_matrix(11,1)=-48.46153846154;
    ref_damping_matrix(11,6)=-759.2307692308; ref_damping_matrix(11,7)=-759.2307692308; ref_damping_matrix(11,11)=1233.076923077;
    ref_damping_matrix(11,12)=-48.46153846154; ref_damping_matrix(11,13)=355.3846153846; ref_damping_matrix(11,18)=452.3076923077;
    ref_damping_matrix(11,19)=452.3076923077; ref_damping_matrix(11,23)=382.3076923077; ref_damping_matrix(12,0)=-1700.192307692;
    ref_damping_matrix(12,1)=-908.6538461538; ref_damping_matrix(12,5)=452.3076923077; ref_damping_matrix(12,6)=690.5769230769;
    ref_damping_matrix(12,7)=-302.8846153846; ref_damping_matrix(12,11)=-48.46153846154; ref_damping_matrix(12,12)=2138.346153846;
    ref_damping_matrix(12,13)=908.6538461538; ref_damping_matrix(12,17)=759.2307692308; ref_damping_matrix(12,18)=-1126.730769231;
    ref_damping_matrix(12,19)=302.8846153846; ref_damping_matrix(12,23)=-355.3846153846; ref_damping_matrix(13,0)=-908.6538461538;
    ref_damping_matrix(13,1)=-1700.192307692; ref_damping_matrix(13,5)=-452.3076923077; ref_damping_matrix(13,6)=302.8846153846;
    ref_damping_matrix(13,7)=-1126.730769231; ref_damping_matrix(13,11)=355.3846153846; ref_damping_matrix(13,12)=908.6538461538;
    ref_damping_matrix(13,13)=2138.346153846; ref_damping_matrix(13,17)=-759.2307692308; ref_damping_matrix(13,18)=-302.8846153846;
    ref_damping_matrix(13,19)=690.5769230769; ref_damping_matrix(13,23)=48.46153846154; ref_damping_matrix(14,2)=-2.355769230769;
    ref_damping_matrix(14,3)=-2.355769230769; ref_damping_matrix(14,4)=2.355769230769; ref_damping_matrix(14,8)=-4.711538461538;
    ref_damping_matrix(14,9)=-4.711538461538; ref_damping_matrix(14,10)=1.346153846154; ref_damping_matrix(14,14)=13.77884615385;
    ref_damping_matrix(14,15)=-5.721153846154; ref_damping_matrix(14,16)=5.721153846154; ref_damping_matrix(14,20)=-4.711538461538;
    ref_damping_matrix(14,21)=-1.346153846154; ref_damping_matrix(14,22)=4.711538461538; ref_damping_matrix(15,2)=2.355769230769;
    ref_damping_matrix(15,3)=1.682692307692; ref_damping_matrix(15,8)=4.711538461538; ref_damping_matrix(15,9)=3.028846153846;
    ref_damping_matrix(15,14)=-5.721153846154; ref_damping_matrix(15,15)=6.394230769231; ref_damping_matrix(15,16)=-2.019230769231;
    ref_damping_matrix(15,20)=-1.346153846154; ref_damping_matrix(15,21)=3.028846153846; ref_damping_matrix(16,2)=-2.355769230769;
    ref_damping_matrix(16,4)=1.682692307692; ref_damping_matrix(16,8)=1.346153846154; ref_damping_matrix(16,10)=3.028846153846;
    ref_damping_matrix(16,14)=5.721153846154; ref_damping_matrix(16,15)=-2.019230769231; ref_damping_matrix(16,16)=6.394230769231;
    ref_damping_matrix(16,20)=-4.711538461538; ref_damping_matrix(16,22)=3.028846153846; ref_damping_matrix(17,0)=-452.3076923077;
    ref_damping_matrix(17,1)=452.3076923077; ref_damping_matrix(17,5)=382.3076923077; ref_damping_matrix(17,6)=48.46153846154;
    ref_damping_matrix(17,7)=355.3846153846; ref_damping_matrix(17,12)=759.2307692308; ref_damping_matrix(17,13)=-759.2307692308;
    ref_damping_matrix(17,17)=1233.076923077; ref_damping_matrix(17,18)=-355.3846153846; ref_damping_matrix(17,19)=-48.46153846154;
    ref_damping_matrix(18,0)=690.5769230769; ref_damping_matrix(18,1)=302.8846153846; ref_damping_matrix(18,5)=-48.46153846154;
    ref_damping_matrix(18,6)=-1700.192307692; ref_damping_matrix(18,7)=908.6538461538; ref_damping_matrix(18,11)=452.3076923077;
    ref_damping_matrix(18,12)=-1126.730769231; ref_damping_matrix(18,13)=-302.8846153846; ref_damping_matrix(18,17)=-355.3846153846;
    ref_damping_matrix(18,18)=2138.346153846; ref_damping_matrix(18,19)=-908.6538461538; ref_damping_matrix(18,23)=759.2307692308;
    ref_damping_matrix(19,0)=-302.8846153846; ref_damping_matrix(19,1)=-1126.730769231; ref_damping_matrix(19,5)=-355.3846153846;
    ref_damping_matrix(19,6)=908.6538461538; ref_damping_matrix(19,7)=-1700.192307692; ref_damping_matrix(19,11)=452.3076923077;
    ref_damping_matrix(19,12)=302.8846153846; ref_damping_matrix(19,13)=690.5769230769; ref_damping_matrix(19,17)=-48.46153846154;
    ref_damping_matrix(19,18)=-908.6538461538; ref_damping_matrix(19,19)=2138.346153846; ref_damping_matrix(19,23)=759.2307692308;
    ref_damping_matrix(20,2)=-4.711538461538; ref_damping_matrix(20,3)=-4.711538461538; ref_damping_matrix(20,4)=-1.346153846154;
    ref_damping_matrix(20,8)=-2.355769230769; ref_damping_matrix(20,9)=-2.355769230769; ref_damping_matrix(20,10)=-2.355769230769;
    ref_damping_matrix(20,14)=-4.711538461538; ref_damping_matrix(20,15)=-1.346153846154; ref_damping_matrix(20,16)=-4.711538461538;
    ref_damping_matrix(20,20)=13.77884615385; ref_damping_matrix(20,21)=-5.721153846154; ref_damping_matrix(20,22)=-5.721153846154;
    ref_damping_matrix(21,2)=4.711538461538; ref_damping_matrix(21,3)=3.028846153846; ref_damping_matrix(21,8)=2.355769230769;
    ref_damping_matrix(21,9)=1.682692307692; ref_damping_matrix(21,14)=-1.346153846154; ref_damping_matrix(21,15)=3.028846153846;
    ref_damping_matrix(21,20)=-5.721153846154; ref_damping_matrix(21,21)=6.394230769231; ref_damping_matrix(21,22)=2.019230769231;
    ref_damping_matrix(22,2)=-1.346153846154; ref_damping_matrix(22,4)=3.028846153846; ref_damping_matrix(22,8)=2.355769230769;
    ref_damping_matrix(22,10)=1.682692307692; ref_damping_matrix(22,14)=4.711538461538; ref_damping_matrix(22,16)=3.028846153846;
    ref_damping_matrix(22,20)=-5.721153846154; ref_damping_matrix(22,21)=2.019230769231; ref_damping_matrix(22,22)=6.394230769231;
    ref_damping_matrix(23,0)=48.46153846154; ref_damping_matrix(23,1)=-355.3846153846; ref_damping_matrix(23,6)=-452.3076923077;
    ref_damping_matrix(23,7)=-452.3076923077; ref_damping_matrix(23,11)=382.3076923077; ref_damping_matrix(23,12)=-355.3846153846;
    ref_damping_matrix(23,13)=48.46153846154; ref_damping_matrix(23,18)=759.2307692308; ref_damping_matrix(23,19)=759.2307692308;
    ref_damping_matrix(23,23)=1233.076923077;

    ConductShellDampingMatrixTest("ShellThinElementCorotational3D4N", ref_damping_matrix);
}

namespace {

/// Orthotropic shell law, with different stiffness in every component of the material axes
class OrthotropicTestShellLaw : public ReissnerMindlinShellElasticConstitutiveLaw
{
public:
    /// If Swapped is true the material is the same one, but rotated 90 degrees
    explicit OrthotropicTestShellLaw(const bool Swapped = false)
        : mSwapped(Swapped)
    {
    }

    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<OrthotropicTestShellLaw>(*this);
    }

    void CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues) override
    {
        const std::size_t x = mSwapped ? 1 : 0;
        const std::size_t y = 1 - x;
        auto& r_D = rValues.GetConstitutiveMatrix();
        noalias(r_D) = ZeroMatrix(8, 8);
        for (std::size_t i = 0; i < 2; ++i) { // Membrane and bending
            const std::size_t block = 3 * i;
            const double factor = (i == 0) ? 1.0 : 0.01;
            r_D(block + x, block + x) = 700.0 * factor;
            r_D(block + y, block + y) = 200.0 * factor;
            r_D(block + x, block + y) = r_D(block + y, block + x) = 50.0 * factor;
            r_D(block + 2, block + 2) = 120.0 * factor;
        }
        r_D(6 + y, 6 + y) = 90.0; // XZ in the material axes
        r_D(6 + x, 6 + x) = 30.0; // YZ in the material axes
        noalias(rValues.GetStressVector()) = prod(r_D, rValues.GetStrainVector());
    }

private:
    bool mSwapped;
};

enum class MaterialDirection {DEFAULT, ANGLE, AXIS, LOCAL_AXIS};

/// Stiffness matrix and mean resultants of a rectangular shell, or of one half of it in the case of triangles, which is not aligned with the global axes. The connectivity starts
/// at FirstNode, but the results are always ordered by the id of the nodes
void CalculateOrthotropicShell(
    const std::string& rElementName,
    const std::size_t FirstNode,
    const bool Swapped,
    const MaterialDirection Direction,
    const double Angle,
    Matrix& rStiffness,
    std::vector<Matrix>& rResultants,
    const bool Isotropic = false)
{
    const std::size_t number_of_nodes = (rElementName.find("3D3N") != std::string::npos) ? 3 : 4;
    const std::size_t system_size = 6 * number_of_nodes;

    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("test", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(ROTATION);
    r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

    // The axis u is horizontal, so it is the default material direction (up to its sign)
    const array_1d<double, 3> u{0.8, 0.6, 0.0};
    const array_1d<double, 3> v{-0.36, 0.48, 0.8};
    const array_1d<double, 4> xi{0.0, 1.5, 1.5, 0.0};
    const array_1d<double, 4> eta{0.0, 0.0, 1.0, 1.0};
    for (std::size_t i = 0; i < number_of_nodes; ++i) {
        const array_1d<double, 3> position = xi[i] * u + eta[i] * v;
        auto p_node = r_model_part.CreateNewNode(i + 1, position[0], position[1], position[2]);
        for (std::size_t j = 0; j < 3; ++j) { // Arbitrary small displacements
            p_node->FastGetSolutionStepValue(DISPLACEMENT)[j] = 1.0e-7 * std::sin(3.0 * i + 5.0 * j + 1.0);
            p_node->FastGetSolutionStepValue(ROTATION)[j] = 1.0e-7 * std::cos(4.0 * i + 2.0 * j);
        }
        noalias(p_node->Coordinates()) += p_node->FastGetSolutionStepValue(DISPLACEMENT);
    }

    auto p_properties = r_model_part.CreateNewProperties(1);
    p_properties->SetValue(THICKNESS, 0.1);
    p_properties->SetValue(YOUNG_MODULUS, 1.0);
    p_properties->SetValue(POISSON_RATIO, 0.0);
    p_properties->SetValue(DENSITY, 1.0);
    if (Isotropic) {
        p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<ReissnerMindlinShellElasticConstitutiveLaw>());
    } else {
        p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<OrthotropicTestShellLaw>(Swapped));
    }

    std::vector<ModelPart::IndexType> ids(number_of_nodes);
    for (std::size_t i = 0; i < number_of_nodes; ++i) {
        ids[i] = (FirstNode + i) % number_of_nodes + 1;
    }
    auto p_element = r_model_part.CreateNewElement(rElementName, 1, ids, p_properties);
    const array_1d<double, 3> axis = std::cos(Angle) * u + std::sin(Angle) * v;
    if (Direction == MaterialDirection::ANGLE) {
        p_element->SetValue(MATERIAL_ORIENTATION_ANGLE, Angle);
    } else if (Direction == MaterialDirection::AXIS) {
        p_element->SetValue(LOCAL_MATERIAL_AXIS_1, axis);
    } else if (Direction == MaterialDirection::LOCAL_AXIS) {
        p_element->SetValue(LOCAL_AXIS_1, axis);
    }

    const auto& r_process_info = r_model_part.GetProcessInfo();
    p_element->Initialize(r_process_info);
    p_element->InitializeSolutionStep(r_process_info);

    Matrix lhs;
    Vector rhs;
    p_element->CalculateLocalSystem(lhs, rhs, r_process_info);
    rStiffness.resize(system_size, system_size, false);
    for (std::size_t i = 0; i < system_size; ++i) {
        for (std::size_t j = 0; j < system_size; ++j) {
            rStiffness(6 * (ids[i / 6] - 1) + i % 6, 6 * (ids[j / 6] - 1) + j % 6) = lhs(i, j);
        }
    }

    rResultants.clear();
    for (const auto* p_variable : {&SHELL_FORCE, &SHELL_MOMENT}) {
        std::vector<Matrix> values;
        p_element->CalculateOnIntegrationPoints(*p_variable, values, r_process_info);
        const Matrix zero = ZeroMatrix(3, 3);
        rResultants.push_back(std::accumulate(values.begin(), values.end(), zero, [](const Matrix& rA, const Matrix& rB) -> Matrix {return rA + rB;}));
    }

    if (Direction == MaterialDirection::AXIS) {
        std::vector<array_1d<double, 3>> axes;
        p_element->CalculateOnIntegrationPoints(LOCAL_MATERIAL_AXIS_1, axes, r_process_info);
        KRATOS_EXPECT_EQ(axes.size(), number_of_nodes);
        for (const auto& r_axis : axes) {
            KRATOS_EXPECT_VECTOR_NEAR(r_axis, axis, 1.0e-6);
        }
    }
}

void ExpectSameShell(const Matrix& rK, const std::vector<Matrix>& rResultants, const Matrix& rRefK, const std::vector<Matrix>& rRefResultants)
{
    KRATOS_EXPECT_MATRIX_NEAR(rK, rRefK, 1.0e-6 * norm_frobenius(rRefK));
    for (std::size_t i = 0; i < rRefResultants.size(); ++i) {
        KRATOS_EXPECT_GT(norm_frobenius(rRefResultants[i]), 0.0);
        KRATOS_EXPECT_MATRIX_NEAR(rResultants[i], rRefResultants[i], 1.0e-5 * norm_frobenius(rRefResultants[i]));
    }
}

}

KRATOS_TEST_CASE_IN_SUITE(MITCThickShellElement_MaterialDirection, KratosStructuralMechanicsFastSuite)
{
    for (const std::string name : {"MITCThickShellElement3D4N", "MITCThickShellCorotationalElement3D4N"}) {
        Matrix ref_K, K;
        std::vector<Matrix> ref_resultants, resultants;

        // By default the material does not depend on the node which is the first one
        CalculateOrthotropicShell(name, 0, false, MaterialDirection::DEFAULT, 0.0, ref_K, ref_resultants);
        for (std::size_t first_node = 1; first_node < 4; ++first_node) {
            CalculateOrthotropicShell(name, first_node, false, MaterialDirection::DEFAULT, 0.0, K, resultants);
            ExpectSameShell(K, resultants, ref_K, ref_resultants);
        }

        // To rotate the axes 90 degrees is the same as to rotate the material
        CalculateOrthotropicShell(name, 0, true, MaterialDirection::ANGLE, Globals::Pi / 2.0, K, resultants);
        ExpectSameShell(K, resultants, ref_K, ref_resultants);

        // With a prescribed direction
        const double angle = Globals::Pi / 6.0;
        CalculateOrthotropicShell(name, 0, false, MaterialDirection::ANGLE, angle, ref_K, ref_resultants);
        for (std::size_t first_node = 0; first_node < 4; ++first_node) {
            CalculateOrthotropicShell(name, first_node, false, MaterialDirection::AXIS, angle, K, resultants);
            ExpectSameShell(K, resultants, ref_K, ref_resultants);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(CSDSG3ThickShellElement_MaterialDirection, KratosStructuralMechanicsFastSuite)
{
    for (const std::string name : {"CSDSG3ThickShellLinearElement3D3N", "CSDSG3ThickShellCorotationalElement3D3N"}) {
        Matrix ref_K, K;
        std::vector<Matrix> ref_resultants, resultants;
        const double angle = Globals::Pi / 6.0;

        // The axes are not relevant for an isotropic material
        CalculateOrthotropicShell(name, 0, false, MaterialDirection::DEFAULT, 0.0, ref_K, ref_resultants, true);
        CalculateOrthotropicShell(name, 0, false, MaterialDirection::LOCAL_AXIS, angle, K, resultants, true);
        ExpectSameShell(K, resultants, ref_K, ref_resultants);

        // By default the material does not depend on the node which is the first one
        CalculateOrthotropicShell(name, 0, false, MaterialDirection::DEFAULT, 0.0, ref_K, ref_resultants);
        for (std::size_t first_node = 1; first_node < 3; ++first_node) {
            CalculateOrthotropicShell(name, first_node, false, MaterialDirection::DEFAULT, 0.0, K, resultants);
            ExpectSameShell(K, resultants, ref_K, ref_resultants);
        }

        // To rotate the axes 90 degrees is the same as to rotate the material
        CalculateOrthotropicShell(name, 0, true, MaterialDirection::ANGLE, Globals::Pi / 2.0, K, resultants);
        ExpectSameShell(K, resultants, ref_K, ref_resultants);

        // With a prescribed direction
        CalculateOrthotropicShell(name, 0, false, MaterialDirection::ANGLE, angle, ref_K, ref_resultants);
        for (std::size_t first_node = 0; first_node < 3; ++first_node) {
            for (const auto direction : {MaterialDirection::AXIS, MaterialDirection::LOCAL_AXIS}) {
                CalculateOrthotropicShell(name, first_node, false, direction, angle, K, resultants);
                ExpectSameShell(K, resultants, ref_K, ref_resultants);
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(CSDSG3ThickShellElement_LeftHandSide, KratosStructuralMechanicsFastSuite)
{
    // The dynamic analyses calculate the stiffness matrix without the residual, for the damping matrix
    for (const std::string name : {"CSDSG3ThickShellLinearElement3D3N", "CSDSG3ThickShellCorotationalElement3D3N"}) {
        Model current_model;
        ModelPart& r_model_part = current_model.CreateModelPart("test");
        CreateShellTestModelPart(name, r_model_part);
        const auto& r_process_info = r_model_part.GetProcessInfo();
        for (auto& r_node : r_model_part.Nodes()) {
            const double x = r_node.X0() + 2.0 * r_node.Y0();
            r_node.FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{0.01 * x, -0.02 * x * x, 0.03 * x * x};
            r_node.FastGetSolutionStepValue(ROTATION) = array_1d<double, 3>{0.02 * x, 0.01 * x * x, -0.01 * x};
            noalias(r_node.Coordinates()) += r_node.FastGetSolutionStepValue(DISPLACEMENT);
        }

        Matrix ref_K, K;
        Vector rhs;
        auto& r_element = r_model_part.GetElement(1);
        r_element.CalculateLocalSystem(ref_K, rhs, r_process_info);
        KRATOS_EXPECT_GT(norm_2(rhs), 0.0);
        r_element.CalculateLeftHandSide(K, r_process_info);
        KRATOS_EXPECT_MATRIX_NEAR(K, ref_K, 1.0e-10 * norm_frobenius(ref_K));
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThickShellElements_ConstitutiveLaws, KratosStructuralMechanicsFastSuite)
{
    // The processes that modify the constitutive laws need the ones used by the element
    for (const std::string name : {"MITCThickShellElement3D4N", "MITCThickShellCorotationalElement3D4N", "CSDSG3ThickShellLinearElement3D3N", "CSDSG3ThickShellCorotationalElement3D3N"}) {
        Model current_model;
        ModelPart& r_model_part = current_model.CreateModelPart("test");
        const std::size_t number_of_nodes = (name.find("3D3N") != std::string::npos) ? 3 : 4;
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(ROTATION);
        r_model_part.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);
        const array_1d<double, 4> x{0.0, 1.0, 1.0, 0.0}, y{0.0, 0.0, 1.0, 1.0};
        std::vector<ModelPart::IndexType> ids;
        for (std::size_t i = 0; i < number_of_nodes; ++i) {
            ids.push_back(i + 1);
            r_model_part.CreateNewNode(i + 1, x[i], y[i], 0.0);
        }
        auto p_properties = r_model_part.CreateNewProperties(1);
        p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<ReissnerMindlinShellElasticConstitutiveLaw>());
        p_properties->SetValue(YOUNG_MODULUS, 1000.0);
        p_properties->SetValue(POISSON_RATIO, 0.3);
        p_properties->SetValue(THICKNESS, 0.1);
        p_properties->SetValue(DENSITY, 1.0);
        auto p_element = r_model_part.CreateNewElement(name, 1, ids, p_properties);
        const auto& r_process_info = r_model_part.GetProcessInfo();
        p_element->Initialize(r_process_info);

        std::vector<ConstitutiveLaw::Pointer> laws;
        p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, laws, r_process_info);
        KRATOS_EXPECT_EQ(laws.size(), number_of_nodes);

        // The initial stress set in the laws is the one of the element
        Vector initial_stress = ZeroVector(8);
        initial_stress[0] = 5.0;
        for (auto& rp_law : laws) {
            KRATOS_EXPECT_EQ(rp_law->GetStrainSize(), 8);
            rp_law->SetInitialState(Kratos::make_intrusive<InitialState>(initial_stress, InitialState::InitialImposingType::STRESS_ONLY));
        }
        std::vector<Matrix> forces;
        p_element->CalculateOnIntegrationPoints(SHELL_FORCE, forces, r_process_info);
        for (const auto& r_force : forces) {
            KRATOS_EXPECT_NEAR(r_force(0, 0), 5.0, 1.0e-10);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ReissnerMindlinShellElasticConstitutiveLaw_InitialState, KratosStructuralMechanicsFastSuite)
{
    const double thickness = 0.1;
    auto p_node = [](const std::size_t Id, const double X, const double Y) { return Kratos::make_intrusive<Node>(Id, X, Y, 0.0); };
    const Quadrilateral3D4<Node> geometry(p_node(1, 0.0, 0.0), p_node(2, 1.0, 0.0), p_node(3, 1.0, 1.0), p_node(4, 0.0, 1.0));
    Properties properties(1);
    properties.SetValue(YOUNG_MODULUS, 1000.0);
    properties.SetValue(POISSON_RATIO, 0.3);
    properties.SetValue(THICKNESS, thickness);
    const ProcessInfo process_info;

    Vector strain(8), stress(8), initial_strain(8), initial_stress(8);
    for (std::size_t i = 0; i < 8; ++i) {
        strain[i] = 0.01 * std::sin(3.0 * i + 1.0);
        initial_strain[i] = 0.01 * std::cos(2.0 * i + 1.0);
        initial_stress[i] = std::cos(5.0 * i);
    }
    const Vector total_strain = strain;
    Matrix D(8, 8);
    ConstitutiveLaw::Parameters parameters(geometry, properties, process_info);
    parameters.SetStrainVector(strain);
    parameters.SetStressVector(stress);
    parameters.SetConstitutiveMatrix(D);
    parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    ReissnerMindlinShellElasticConstitutiveLaw law;

    for (const std::size_t size : {8, 3}) {
        // The state with 3 components is uniform through the thickness
        initial_strain.resize(size, true);
        initial_stress.resize(size, true);
        law.SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain, initial_stress));
        Vector elastic_strain = total_strain, expected_stress = ZeroVector(8);
        for (std::size_t i = 0; i < size; ++i) {
            elastic_strain[i] -= initial_strain[i];
            expected_stress[i] = (size == 3) ? thickness * initial_stress[i] : initial_stress[i];
        }

        // The strain is not modified, so the result is always the same
        for (std::size_t i = 0; i < 2; ++i) {
            law.CalculateMaterialResponseCauchy(parameters);
            const Vector reference = expected_stress + prod(D, elastic_strain);
            KRATOS_EXPECT_VECTOR_NEAR(stress, reference, 1.0e-10);
            KRATOS_EXPECT_VECTOR_NEAR(strain, total_strain, 1.0e-16);
        }

        // The stresses in the surfaces are the ones of the resultants
        Matrix force, moment, top, middle, bottom;
        law.CalculateValue(parameters, SHELL_FORCE, force);
        law.CalculateValue(parameters, SHELL_MOMENT, moment);
        law.CalculateValue(parameters, SHELL_STRESS_TOP_SURFACE, top);
        law.CalculateValue(parameters, SHELL_STRESS_MIDDLE_SURFACE, middle);
        law.CalculateValue(parameters, SHELL_STRESS_BOTTOM_SURFACE, bottom);
        const Matrix reference_force = thickness * middle;
        const Matrix reference_moment = std::pow(thickness, 2) / 12.0 * (top - bottom);
        KRATOS_EXPECT_MATRIX_NEAR(force, reference_force, 1.0e-10);
        KRATOS_EXPECT_MATRIX_NEAR(moment, reference_moment, 1.0e-10);
        double von_mises;
        law.CalculateValue(parameters, VON_MISES_STRESS_TOP_SURFACE, von_mises);
        KRATOS_EXPECT_NEAR(von_mises, std::sqrt(std::pow(top(0, 0), 2) + std::pow(top(1, 1), 2) - top(0, 0) * top(1, 1) + 3.0 * std::pow(top(0, 1), 2)), 1.0e-10);

        // Free expansion
        law.SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain));
        strain.clear();
        for (std::size_t i = 0; i < size; ++i) {
            strain[i] = initial_strain[i];
        }
        law.CalculateMaterialResponseCauchy(parameters);
        KRATOS_EXPECT_NEAR(norm_2(stress), 0.0, 1.0e-10);
        law.CalculateValue(parameters, VON_MISES_STRESS, von_mises);
        KRATOS_EXPECT_NEAR(von_mises, 0.0, 1.0e-10);
        noalias(strain) = total_strain;
    }

    law.SetInitialState(Kratos::make_intrusive<InitialState>(Vector(ZeroVector(6))));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        law.CalculateMaterialResponseCauchy(parameters),
        "The initial strain and stress of a shell must have 3 (membrane) or 8 (membrane, bending and shear) components, not 6");
}

}
}
