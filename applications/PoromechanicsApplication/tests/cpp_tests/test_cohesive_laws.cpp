//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    PoromechanicsApplication developers
//

// System includes
#include <cmath>
#include <string>
#include <vector>

// Project includes
#include "poromechanics_fast_suite.h"
#include "containers/model.h"
#include "includes/constitutive_law.h"
#include "includes/kratos_components.h"
#include "includes/model_part.h"
#include "includes/stream_serializer.h"
#include "geometries/hexahedra_interface_3d_8.h"
#include "geometries/quadrilateral_interface_2d_4.h"

// Application includes
#include "poromechanics_application_variables.h"

namespace Kratos::Testing
{

namespace
{

constexpr double yield_stress = 2.0;
constexpr double critical_displacement = 0.1;
constexpr double damage_threshold = 0.05;

/// One integration point of an interface, driven by the relative displacement.
class CohesivePointTester
{
public:
    CohesivePointTester(ModelPart& rModelPart, const std::string& rLawName)
        : mrProcessInfo(rModelPart.GetProcessInfo())
    {
        const bool is_3d = rLawName.find("3D") != std::string::npos;
        mSize = is_3d ? 3 : 2;

        rModelPart.AddNodalSolutionStepVariable(INITIAL_STRESS_TENSOR);
        std::vector<Node::Pointer> nodes;
        const std::vector<std::vector<double>> coordinates = is_3d ?
            std::vector<std::vector<double>>{{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,0.01},{1,0,0.01},{1,1,0.01},{0,1,0.01}} :
            std::vector<std::vector<double>>{{0,0,0},{1,0,0},{1,0.01,0},{0,0.01,0}};
        for (std::size_t i = 0; i < coordinates.size(); ++i) {
            auto p_node = rModelPart.CreateNewNode(i + 1, coordinates[i][0], coordinates[i][1], coordinates[i][2]);
            p_node->FastGetSolutionStepValue(INITIAL_STRESS_TENSOR) = ZeroMatrix(3, 3);
            nodes.push_back(p_node);
        }
        if (is_3d) {
            mpGeometry = Kratos::make_shared<HexahedraInterface3D8<Node>>(nodes[0], nodes[1], nodes[2], nodes[3], nodes[4], nodes[5], nodes[6], nodes[7]);
        } else {
            mpGeometry = Kratos::make_shared<QuadrilateralInterface2D4<Node>>(nodes[0], nodes[1], nodes[2], nodes[3]);
        }

        mpProperties = rModelPart.CreateNewProperties(0);
        Properties& r_properties = *mpProperties;
        r_properties.SetValue(YOUNG_MODULUS, 100.0);
        r_properties.SetValue(YIELD_STRESS, yield_stress);
        r_properties.SetValue(CRITICAL_DISPLACEMENT, critical_displacement);
        r_properties.SetValue(DAMAGE_THRESHOLD, damage_threshold);
        r_properties.SetValue(FRICTION_COEFFICIENT, 0.4);
        r_properties.SetValue(NORMAL_STIFFNESS, 400.0);
        r_properties.SetValue(SHEAR_STIFFNESS, 200.0);
        r_properties.SetValue(PENALTY_STIFFNESS, 1.0);
        r_properties.SetValue(TENSILE_STRENGTH, yield_stress);
        r_properties.SetValue(FRACTURE_ENERGY, 0.1);
        r_properties.SetValue(SHEAR_FRACTURE_ENERGY, 0.1);
        r_properties.SetValue(STATE_VARIABLE, 1.0e-6);
        r_properties.SetValue(BETA_EQSTRAIN_SHEAR_FACTOR, 1.0);
        r_properties.SetValue(DAMAGE_EVOLUTION_LAW, 1);
        r_properties.SetValue(FRICTION_ANGLE, 30.0);
        r_properties.SetValue(DILATANCY_ANGLE, 5.0);
        r_properties.SetValue(COHESION, 1.5);

        mShapeFunctions = ScalarVector(coordinates.size(), 1.0 / coordinates.size());
        mpLaw = KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone();
        mpLaw->InitializeMaterial(r_properties, *mpGeometry, mShapeFunctions);
    }

    /// Computes the traction. If Finalize is true, the step is finalized afterwards.
    Vector Step(const double Shear, const double Normal, const bool Finalize)
    {
        Vector strain = ZeroVector(mSize);
        strain[0] = Shear;
        strain[mSize - 1] = Normal;
        Vector stress = ZeroVector(mSize);
        Matrix tangent = ZeroMatrix(mSize, mSize);
        Matrix gradient = ZeroMatrix(mSize, mSize);
        Matrix shape_functions_derivatives = ZeroMatrix(mpGeometry->size(), mSize);
        const double determinant = 1.0;

        ConstitutiveLaw::Parameters values(*mpGeometry, *mpProperties, mrProcessInfo);
        values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS);
        values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
        values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
        // In these laws the flag means that the interface is open
        if (Normal >= 0.0) values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRAIN_ENERGY);
        values.SetStrainVector(strain);
        values.SetStressVector(stress);
        values.SetConstitutiveMatrix(tangent);
        values.SetShapeFunctionsValues(mShapeFunctions);
        values.SetShapeFunctionsDerivatives(shape_functions_derivatives);
        values.SetDeformationGradientF(gradient);
        values.SetDeterminantF(determinant);

        mpLaw->CalculateMaterialResponseCauchy(values);
        if (Finalize) mpLaw->FinalizeMaterialResponseCauchy(values);
        return stress;
    }

    /// Replaces the law by a copy that went through the serializer.
    void Restart()
    {
        StreamSerializer serializer;
        serializer.save("Law", mpLaw);
        ConstitutiveLaw::Pointer p_loaded;
        serializer.load("Law", p_loaded);
        mpLaw = p_loaded;
    }

private:
    const ProcessInfo& mrProcessInfo;
    std::size_t mSize = 0;
    Geometry<Node>::Pointer mpGeometry;
    Properties::Pointer mpProperties;
    Vector mShapeFunctions;
    ConstitutiveLaw::Pointer mpLaw;
};

const std::vector<std::string> cohesive_law_names = {
    "ElasticCohesive2DLaw", "ElasticCohesive3DLaw",
    "BilinearCohesive2DLaw", "BilinearCohesive3DLaw",
    "ExponentialCohesive2DLaw", "ExponentialCohesive3DLaw",
    "IsotropicDamageCohesive2DLaw", "IsotropicDamageCohesive3DLaw",
    "ElastoPlasticMohrCoulombCohesive2DLaw", "ElastoPlasticMohrCoulombCohesive3DLaw",
    "ElastoPlasticModMohrCoulombCohesive2DLaw", "ElastoPlasticModMohrCoulombCohesive3DLaw"
};

} // namespace

/// Without IS_CONVERGED in the process info the damage must be saved.
KRATOS_TEST_CASE_IN_SUITE(BilinearCohesiveLawCommitsWithoutConvergenceFlag, KratosPoromechanicsFastSuite)
{
    for (const std::string law_name : {"BilinearCohesive2DLaw", "BilinearCohesive3DLaw"}) {
        Model model;
        auto& r_model_part = model.CreateModelPart("Main");
        CohesivePointTester tester(r_model_part, law_name);
        KRATOS_EXPECT_FALSE(r_model_part.GetProcessInfo().Has(IS_CONVERGED));

        // Open to one half of the critical displacement, then unload to one quarter
        tester.Step(0.0, 0.5 * critical_displacement, true);
        const Vector stress = tester.Step(0.0, 0.25 * critical_displacement, false);

        const double damaged_stiffness = yield_stress * (1.0 - 0.5) / ((1.0 - damage_threshold) * 0.5 * critical_displacement);
        KRATOS_EXPECT_NEAR(stress[stress.size() - 1], damaged_stiffness * 0.25 * critical_displacement, 1.0e-12);
    }
}

/// A step that is finalized without convergence must not change the history.
KRATOS_TEST_CASE_IN_SUITE(BilinearCohesiveLawDoesNotCommitUnconvergedStep, KratosPoromechanicsFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    CohesivePointTester tester(r_model_part, "BilinearCohesive3DLaw");
    r_model_part.GetProcessInfo().SetValue(IS_CONVERGED, false);

    const double opening = 0.5 * damage_threshold * critical_displacement;
    const double stress_before = tester.Step(0.0, opening, false)[2];
    tester.Step(0.0, 0.5 * critical_displacement, true);
    KRATOS_EXPECT_DOUBLE_EQ(tester.Step(0.0, opening, false)[2], stress_before);

    r_model_part.GetProcessInfo().SetValue(IS_CONVERGED, true);
    tester.Step(0.0, 0.5 * critical_displacement, true);
    KRATOS_EXPECT_LT(tester.Step(0.0, opening, false)[2], 0.5 * stress_before);
}

/// The work of a complete opening is the fracture energy, with and without a restart.
KRATOS_TEST_CASE_IN_SUITE(BilinearCohesiveLawFractureEnergy, KratosPoromechanicsFastSuite)
{
    for (const bool restart : {false, true}) {
        Model model;
        auto& r_model_part = model.CreateModelPart("Main");
        CohesivePointTester tester(r_model_part, "BilinearCohesive3DLaw");

        constexpr int number_of_steps = 100; // The peak and the end of the curve are both sampled
        double work = 0.0;
        double old_stress = 0.0;
        for (int i = 1; i <= number_of_steps; ++i) {
            const double opening = critical_displacement * i / number_of_steps;
            // The law computes the stress with the saved damage, so evaluate it after saving
            tester.Step(0.0, opening, true);
            const double stress = tester.Step(0.0, opening, false)[2];
            work += 0.5 * (stress + old_stress) * critical_displacement / number_of_steps;
            old_stress = stress;
            if (restart && i == number_of_steps / 2) tester.Restart();
        }
        KRATOS_EXPECT_NEAR(work, 0.5 * yield_stress * critical_displacement, 1.0e-10);
    }
}

/// Every law must give the same tractions with and without a restart.
KRATOS_TEST_CASE_IN_SUITE(CohesiveLawsRestart, KratosPoromechanicsFastSuite)
{
    // Relative displacements (shear, normal). The restart is done after the third step.
    const std::vector<std::pair<double, double>> path = {
        {0.004, 0.006}, {0.01, 0.012}, {0.02, 0.02}, {0.01, 0.008}, {0.02, 0.022}, {-0.01, 0.01}, {0.03, -0.002}, {0.01, 0.001}};

    for (const auto& r_law_name : cohesive_law_names) {
        Model model;
        CohesivePointTester continuous(model.CreateModelPart("Continuous"), r_law_name);
        CohesivePointTester restarted(model.CreateModelPart("Restarted"), r_law_name);

        for (std::size_t i = 0; i < path.size(); ++i) {
            const Vector reference = continuous.Step(path[i].first, path[i].second, true);
            const Vector stress = restarted.Step(path[i].first, path[i].second, true);
            for (std::size_t j = 0; j < reference.size(); ++j) {
                KRATOS_EXPECT_DOUBLE_EQ(stress[j], reference[j]) << r_law_name << " step " << i;
            }
            if (i == 2) restarted.Restart();
        }
    }
}

} // namespace Kratos::Testing
