// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos StructuralMechanicsApplication Team
//

// System includes
#include <cmath>
#include <filesystem>
#include <fstream>

// Project includes
#include "containers/model.h"
#include "includes/stream_serializer.h"
#include "includes/variables.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"
#include "custom_constitutive/elastic_isotropic_3d.h"
#include "custom_constitutive/integrated_beam_constitutive_law.h"
#include "custom_utilities/beam_cross_section.h"

namespace Kratos::Testing
{

namespace
{
void WriteRectangularSectionMdpa(
    const std::string& rBasePath,
    const double YMin,
    const double YMax,
    const double ZMin,
    const double ZMax
)
{
    std::ofstream out(rBasePath + ".mdpa");
    out << "Begin ModelPartData\nEnd ModelPartData\n\n";
    out << "Begin Properties 0\nEnd Properties\n\n";
    out << "Begin Nodes\n";
    out << "  1 " << YMin << " " << ZMin << " 0.0\n";
    out << "  2 " << YMax << " " << ZMin << " 0.0\n";
    out << "  3 " << YMax << " " << ZMax << " 0.0\n";
    out << "  4 " << YMin << " " << ZMax << " 0.0\n";
    out << "End Nodes\n\n";
    out << "Begin Elements Element2D4N\n";
    out << "  1 0 1 2 3 4\n";
    out << "End Elements\n";
    out.close();
}

void WriteCompositeTwoPartSectionMdpa(const std::string& rBasePath)
{
    // Bottom part (SteelGirder): y in [-0.1, 0.1], z in [-0.2, 0.0] -> area = 0.04, z_c = -0.1
    // Top part (ConcreteDeck):   y in [-0.3, 0.3], z in [ 0.0, 0.2] -> area = 0.12, z_c = +0.1
    std::ofstream out(rBasePath + ".mdpa");
    out << "Begin ModelPartData\nEnd ModelPartData\n\n";
    out << "Begin Properties 0\nEnd Properties\n\n";
    out << "Begin Nodes\n";
    out << "  1 -0.1 -0.2 0.0\n";
    out << "  2  0.1 -0.2 0.0\n";
    out << "  3  0.1  0.0 0.0\n";
    out << "  4 -0.1  0.0 0.0\n";
    out << "  5 -0.3  0.0 0.0\n";
    out << "  6  0.3  0.0 0.0\n";
    out << "  7  0.3  0.2 0.0\n";
    out << "  8 -0.3  0.2 0.0\n";
    out << "End Nodes\n\n";
    out << "Begin Elements Element2D4N\n";
    out << "  1 0 1 2 3 4\n";
    out << "  2 0 5 6 7 8\n";
    out << "End Elements\n\n";
    out << "Begin SubModelPart SteelGirder\n";
    out << "  Begin SubModelPartNodes\n    1\n    2\n    3\n    4\n  End SubModelPartNodes\n";
    out << "  Begin SubModelPartElements\n    1\n  End SubModelPartElements\n";
    out << "End SubModelPart\n\n";
    out << "Begin SubModelPart ConcreteDeck\n";
    out << "  Begin SubModelPartNodes\n    5\n    6\n    7\n    8\n  End SubModelPartNodes\n";
    out << "  Begin SubModelPartElements\n    2\n  End SubModelPartElements\n";
    out << "End SubModelPart\n";
    out.close();
}
} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(BeamCrossSectionRectangularElastic3D, KratosStructuralMechanicsFastSuite)
{
    BeamCrossSection::ClearCache();
    const std::string base_path = (std::filesystem::temp_directory_path() / "kratos_test_rect_section").string();
    const double b = 0.2; // width along y
    const double h = 0.4; // height along z
    WriteRectangularSectionMdpa(base_path, -0.5 * b, 0.5 * b, -0.5 * h, 0.5 * h);

    const double E = 200.0e9;
    const double nu = 0.3;
    const double G = E / (2.0 * (1.0 + nu));
    const double rho = 7850.0;

    Properties::Pointer p_props = Kratos::make_shared<Properties>(1);
    p_props->SetValue(BEAM_SECTION_MESH_FILE, base_path);
    p_props->SetValue(BEAM_SECTION_INTEGRATION_ORDER, 2);

    Properties::Pointer p_sub = Kratos::make_shared<Properties>(11);
    p_sub->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<ElasticIsotropic3D>());
    p_sub->SetValue(YOUNG_MODULUS, E);
    p_sub->SetValue(POISSON_RATIO, nu);
    p_sub->SetValue(DENSITY, rho);
    p_props->AddSubProperties(p_sub);

    Model model;
    ModelPart& r_mp = model.CreateModelPart("BeamTest");
    auto p_n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    Line3D2<Node> geom(p_n1, p_n2);

    Integrated3DBeamConstitutiveLaw cl;
    Vector dummy_N;
    cl.InitializeMaterial(*p_props, geom, dummy_N);

    const auto& r_sec = *(cl.pGetCrossSection());
    const double expected_A = b * h;
    const double expected_Iy = b * h * h * h / 12.0; // int z^2 dA
    const double expected_Iz = h * b * b * b / 12.0; // int y^2 dA

    KRATOS_EXPECT_NEAR(r_sec.GetCrossArea(), expected_A, 1.0e-12);
    KRATOS_EXPECT_NEAR(r_sec.GetIy(), expected_Iy, 1.0e-12);
    KRATOS_EXPECT_NEAR(r_sec.GetIz(), expected_Iz, 1.0e-12);
    KRATOS_EXPECT_NEAR(r_sec.GetIyz(), 0.0, 1.0e-12);
    KRATOS_EXPECT_NEAR(r_sec.GetMassPerUnitLength(), rho * expected_A, 1.0e-8);

    // Evaluate generalized strain: [eps_x, kappa_x, kappa_y, kappa_z, gamma_xy, gamma_xz]
    Vector strain(6);
    strain[0] = 1.0e-3;
    strain[1] = 2.0e-3;
    strain[2] = 3.0e-3;
    strain[3] = 4.0e-3;
    strain[4] = 5.0e-4;
    strain[5] = 6.0e-4;
    Vector stress(6, 0.0);
    Matrix D(6, 6, 0.0);

    ProcessInfo pi;
    ConstitutiveLaw::Parameters params(geom, *p_props, pi);
    params.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    params.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    params.SetStrainVector(strain);
    params.SetStressVector(stress);
    params.SetConstitutiveMatrix(D);

    cl.CalculateMaterialResponseCauchy(params);

    KRATOS_EXPECT_NEAR(D(0, 0), E * expected_A, 1.0e-6 * E * expected_A);
    KRATOS_EXPECT_NEAR(D(1, 1), G * (expected_Iy + expected_Iz), 1.0e-6 * G * (expected_Iy + expected_Iz));
    KRATOS_EXPECT_NEAR(D(2, 2), E * expected_Iy, 1.0e-6 * E * expected_Iy);
    KRATOS_EXPECT_NEAR(D(3, 3), E * expected_Iz, 1.0e-6 * E * expected_Iz);
    KRATOS_EXPECT_NEAR(D(4, 4), G * expected_A, 1.0e-6 * G * expected_A);
    KRATOS_EXPECT_NEAR(D(5, 5), G * expected_A, 1.0e-6 * G * expected_A);

    KRATOS_EXPECT_NEAR(stress[0], D(0, 0) * strain[0], 1.0e-6 * std::abs(stress[0]));
    KRATOS_EXPECT_NEAR(stress[1], D(1, 1) * strain[1], 1.0e-6 * std::abs(stress[1]));
    KRATOS_EXPECT_NEAR(stress[2], D(2, 2) * strain[2], 1.0e-6 * std::abs(stress[2]));
    KRATOS_EXPECT_NEAR(stress[3], D(3, 3) * strain[3], 1.0e-6 * std::abs(stress[3]));
    KRATOS_EXPECT_NEAR(stress[4], D(4, 4) * strain[4], 1.0e-6 * std::abs(stress[4]));
    KRATOS_EXPECT_NEAR(stress[5], D(5, 5) * strain[5], 1.0e-6 * std::abs(stress[5]));

    // Verify lateral stress condensation (sigma_yy = sigma_zz = tau_yz = 0) at every fiber
    for (const auto& r_s : r_sec.GetFiberStresses()) {
        KRATOS_EXPECT_NEAR(r_s[1], 0.0, 1.0e-6);
        KRATOS_EXPECT_NEAR(r_s[2], 0.0, 1.0e-6);
        KRATOS_EXPECT_NEAR(r_s[4], 0.0, 1.0e-6);
    }

    std::filesystem::remove(base_path + ".mdpa");
}

KRATOS_TEST_CASE_IN_SUITE(BeamCrossSectionCompositeSubModelParts, KratosStructuralMechanicsFastSuite)
{
    BeamCrossSection::ClearCache();
    const std::string base_path = (std::filesystem::temp_directory_path() / "kratos_test_composite_section").string();
    WriteCompositeTwoPartSectionMdpa(base_path);

    const double E_steel = 210.0e9;
    const double E_conc = 30.0e9;
    const double rho_steel = 7850.0;
    const double rho_conc = 2500.0;

    Properties::Pointer p_props = Kratos::make_shared<Properties>(2);
    p_props->SetValue(BEAM_SECTION_MESH_FILE, base_path);
    p_props->SetValue(BEAM_SECTION_INTEGRATION_ORDER, 2);

    Properties::Pointer p_steel = Kratos::make_shared<Properties>(21);
    p_steel->SetValue(IDENTIFIER, std::string("SteelGirder"));
    p_steel->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<ElasticIsotropic3D>());
    p_steel->SetValue(YOUNG_MODULUS, E_steel);
    p_steel->SetValue(POISSON_RATIO, 0.3);
    p_steel->SetValue(DENSITY, rho_steel);
    p_props->AddSubProperties(p_steel);

    Properties::Pointer p_conc = Kratos::make_shared<Properties>(22);
    p_conc->SetValue(IDENTIFIER, std::string("ConcreteDeck"));
    p_conc->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<ElasticIsotropic3D>());
    p_conc->SetValue(YOUNG_MODULUS, E_conc);
    p_conc->SetValue(POISSON_RATIO, 0.2);
    p_conc->SetValue(DENSITY, rho_conc);
    p_props->AddSubProperties(p_conc);

    Model model;
    ModelPart& r_mp = model.CreateModelPart("CompositeTest");
    auto p_n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    Line3D2<Node> geom(p_n1, p_n2);

    Integrated3DBeamConstitutiveLaw cl;
    Vector dummy_N;
    cl.InitializeMaterial(*p_props, geom, dummy_N);

    const auto& r_sec = *(cl.pGetCrossSection());
    const double A_steel = 0.2 * 0.2;
    const double A_conc = 0.6 * 0.2;
    const double expected_EA = E_steel * A_steel + E_conc * A_conc;
    // First moment of stiffness: int E * z dA = E_steel * A_steel * (-0.1) + E_conc * A_conc * (+0.1)
    const double expected_EA_z = E_steel * A_steel * (-0.1) + E_conc * A_conc * 0.1;
    // Second moment about y (z=0): I_y = b*h^3/12 + A*d^2
    const double Iy_steel = 0.2 * std::pow(0.2, 3) / 12.0 + A_steel * 0.01;
    const double Iy_conc = 0.6 * std::pow(0.2, 3) / 12.0 + A_conc * 0.01;
    const double expected_EIy = E_steel * Iy_steel + E_conc * Iy_conc;

    const auto& r_D0 = r_sec.GetInitialElasticStiffness();
    KRATOS_EXPECT_NEAR(r_D0(0, 0), expected_EA, 1.0e-6 * expected_EA);
    KRATOS_EXPECT_NEAR(r_D0(0, 2), expected_EA_z, 1.0e-6 * std::abs(expected_EA_z));
    KRATOS_EXPECT_NEAR(r_D0(2, 0), expected_EA_z, 1.0e-6 * std::abs(expected_EA_z));
    KRATOS_EXPECT_NEAR(r_D0(2, 2), expected_EIy, 1.0e-6 * expected_EIy);
    KRATOS_EXPECT_NEAR(r_sec.GetMassPerUnitLength(), rho_steel * A_steel + rho_conc * A_conc, 1.0e-8);

    // Serialization round-trip check
    StreamSerializer serializer;
    serializer.save("IntegratedCL", cl);
    Integrated3DBeamConstitutiveLaw loaded_cl;
    serializer.load("IntegratedCL", loaded_cl);

    KRATOS_EXPECT_NEAR(loaded_cl.pGetCrossSection()->GetCrossArea(), A_steel + A_conc, 1.0e-12);
    KRATOS_EXPECT_NEAR(loaded_cl.pGetCrossSection()->GetInitialElasticStiffness()(0, 2), expected_EA_z, 1.0e-6 * std::abs(expected_EA_z));

    std::filesystem::remove(base_path + ".mdpa");
}

} // namespace Kratos::Testing
