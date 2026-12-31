// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes

// Project includes
#include "containers/model.h"
#include "geometries/quadrilateral_2d_4.h"
#include "includes/stream_serializer.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{
namespace
{

/// The in-plane components of the 3D vectors
constexpr std::array<std::size_t, 3> InPlaneComponents = {0, 1, 3};

/// One law of each family
const std::vector<std::string> LawNames {"SmallStrainIsotropicPlasticityPlaneStrainVonMisesVonMises", "SmallStrainKinematicPlasticityPlaneStrainVonMisesVonMises",
        "SmallStrainIsotropicDamagePlaneStrainVonMises", "SmallStrainThermalIsotropicDamagePlaneStrainVonMises",
        "SmallStrainDplusDminusDamageVonMisesVonMises2D", "SmallStrainOrthotropicDamageVonMises2D"};

/**
* @brief Evaluates a law with in-plane strains. The 3D laws are evaluated without strain through the thickness
*/
class PlaneStrainTester
{
public:
    PlaneStrainTester(const std::string& rLawName, Model& rModel)
        : mpLaw(KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone())
    {
        auto& r_model_part = rModel.CreateModelPart(rLawName);
        r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
        mpGeometry = Kratos::make_shared<Quadrilateral2D4<Node>>(
            r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0), r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0),
            r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0), r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0));
        mProperties.SetValue(YOUNG_MODULUS, 1000.0);
        mProperties.SetValue(POISSON_RATIO, 0.3);
        mProperties.SetValue(YIELD_STRESS, 1.0);
        mProperties.SetValue(YIELD_STRESS_TENSION, 1.0);
        mProperties.SetValue(YIELD_STRESS_COMPRESSION, 2.0);
        mProperties.SetValue(FRACTURE_ENERGY, 1.0);
        mProperties.SetValue(FRACTURE_ENERGY_COMPRESSION, 1.0);
        mProperties.SetValue(FRICTION_ANGLE, 32.0);
        mProperties.SetValue(DILATANCY_ANGLE, 16.0);
        mProperties.SetValue(COHESION, 1.0 / std::cos(32.0 * Globals::Pi / 180.0)); // The initial threshold of Mohr-Coulomb is equal to the yield stress
        mProperties.SetValue(SOFTENING_TYPE, 1);
        mProperties.SetValue(HARDENING_CURVE, 3); // Perfect plasticity
        mProperties.SetValue(KINEMATIC_HARDENING_TYPE, 0);
        mProperties.SetValue(KINEMATIC_PLASTICITY_PARAMETERS, Vector(1, 100.0));
        mProperties.SetValue(THERMAL_EXPANSION_COEFFICIENT, 1.0e-5);
        mProperties.SetValue(REFERENCE_TEMPERATURE, 0.0);
        mpLaw->InitializeMaterial(mProperties, *mpGeometry, mShapeFunctions);
    }

    /// Calculates the stress and the tangent with the strain (XX, YY, XY), and updates the state of the material
    void Calculate(const array_1d<double, 3>& rStrain)
    {
        const std::size_t size = mpLaw->GetStrainSize();
        Vector strain(size), stress = ZeroVector(size);
        Matrix tangent = ZeroMatrix(size, size), deformation_gradient = IdentityMatrix(size == 6 ? 3 : 2);
        ConstitutiveLaw::Parameters parameters(*mpGeometry, mProperties, mProcessInfo);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
        parameters.SetShapeFunctionsValues(mShapeFunctions);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(tangent);
        parameters.SetDeformationGradientF(deformation_gradient);
        parameters.SetDeterminantF(1.0);

        // The laws can modify the strain, so it is set before each call
        auto set_strain = [&]() {
            noalias(strain) = ZeroVector(size);
            for (std::size_t i = 0; i < 3; ++i) strain[Component(i)] = rStrain[i];
        };

        set_strain();
        mpLaw->CalculateMaterialResponseCauchy(parameters);
        for (std::size_t i = 0; i < 3; ++i) {
            mStress[i] = stress[Component(i)];
            for (std::size_t j = 0; j < 3; ++j) {
                mTangent(i, j) = tangent(Component(i), Component(j));
            }
        }

        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
        set_strain();
        mUniaxialStress = 0.0;
        mpLaw->CalculateValue(parameters, UNIAXIAL_STRESS, mUniaxialStress);

        set_strain();
        mpLaw->FinalizeMaterialResponseCauchy(parameters);
    }

    double GetValue(const Variable<double>& rVariable)
    {
        double value = 0.0;
        return mpLaw->GetValue(rVariable, value);
    }

    std::size_t Component(const std::size_t Index) const
    {
        return mpLaw->GetStrainSize() == 6 ? InPlaneComponents[Index] : Index;
    }

    ConstitutiveLaw::Pointer mpLaw;
    Geometry<Node>::Pointer mpGeometry;
    Properties mProperties;
    ProcessInfo mProcessInfo;
    Vector mShapeFunctions = Vector(4, 0.25);
    array_1d<double, 3> mStress;
    BoundedMatrix<double, 3, 3> mTangent;
    double mUniaxialStress = 0.0;
};

/// Loading, unloading and loading in other direction, with shear. There is always tension and compression, since the Simo-Ju equivalent stress of the d+/d- laws is not defined without them
std::vector<array_1d<double, 3>> CreateStrainPath()
{
    std::vector<array_1d<double, 3>> path;
    array_1d<double, 3> strain = ZeroVector(3);
    for (const auto& r_increment : {array_1d<double, 3>{3.0e-4, -1.5e-4, 2.0e-4}, array_1d<double, 3>{-1.0e-4, 0.0, -1.0e-4}, array_1d<double, 3>{-3.0e-4, 3.0e-4, 1.0e-4}}) {
        for (std::size_t step = 0; step < 8; ++step) {
            strain += r_increment;
            path.push_back(strain);
        }
    }
    return path;
}

void CheckSameResults(PlaneStrainTester& rLaw, PlaneStrainTester& rReference, const std::string& rMessage, const double Tolerance = 1.0e-10)
{
    for (std::size_t i = 0; i < 3; ++i) {
        KRATOS_EXPECT_NEAR(rLaw.mStress[i], rReference.mStress[i], Tolerance) << rMessage;
        for (std::size_t j = 0; j < 3; ++j) {
            KRATOS_EXPECT_NEAR(rLaw.mTangent(i, j), rReference.mTangent(i, j), 1000.0 * Tolerance) << rMessage;
        }
    }
    KRATOS_EXPECT_NEAR(rLaw.mUniaxialStress, rReference.mUniaxialStress, Tolerance) << rMessage;
    for (const auto p_variable : {&PLASTIC_DISSIPATION, &DAMAGE, &DAMAGE_TENSION, &DAMAGE_COMPRESSION}) {
        KRATOS_EXPECT_NEAR(rLaw.GetValue(*p_variable), rReference.GetValue(*p_variable), Tolerance) << rMessage << " " << p_variable->Name();
    }
}

/// The plane strain laws of a family with the corresponding 3D laws
std::vector<std::pair<std::string, std::string>> GetLawNames(const std::string& rFamily, const std::string& rPlaneStrain)
{
    std::vector<std::pair<std::string, std::string>> names;
    for (const auto& r_component : KratosComponents<ConstitutiveLaw>::GetComponents()) {
        const std::string& r_name = r_component.first;
        const std::size_t position = r_name.find(rPlaneStrain);
        // The laws with own implementation end in 2DLaw
        if (r_name.rfind(rFamily, 0) == 0 && position != std::string::npos && r_name.find("2DLaw") == std::string::npos) {
            std::string name_3d = r_name;
            names.emplace_back(r_name, name_3d.replace(position, rPlaneStrain.size(), "3D"));
        }
    }
    return names;
}

void CheckFamily(const std::string& rFamily, const std::string& rPlaneStrain, const std::size_t NumberOfLaws, const double Temperature = 0.0)
{
    const auto names = GetLawNames(rFamily, rPlaneStrain);
    KRATOS_EXPECT_EQ(names.size(), NumberOfLaws);
    Model model;
    for (const auto& [r_name, r_name_3d] : names) {
        PlaneStrainTester law(r_name, model);
        PlaneStrainTester law_3d(r_name_3d, model);
        for (std::size_t i = 0; i < 4; ++i) {
            (*law.mpGeometry)[i].FastGetSolutionStepValue(TEMPERATURE) = Temperature * (i + 1);
            (*law_3d.mpGeometry)[i].FastGetSolutionStepValue(TEMPERATURE) = Temperature * (i + 1);
        }
        KRATOS_EXPECT_EQ(law.mpLaw->GetStrainSize(), 3);
        KRATOS_EXPECT_EQ(law.mpLaw->WorkingSpaceDimension(), 2);
        double non_linearity = 0.0;
        for (const auto& r_strain : CreateStrainPath()) {
            law.Calculate(r_strain);
            law_3d.Calculate(r_strain);
            CheckSameResults(law, law_3d, r_name);
            non_linearity += law.GetValue(PLASTIC_DISSIPATION) + law.GetValue(DAMAGE) + law.GetValue(DAMAGE_TENSION);
        }
        KRATOS_EXPECT_GT(non_linearity, 0.0) << r_name;
    }
}

}

/**
* Check that the plane strain laws are equal to the 3D ones without strain through the thickness
*/
KRATOS_TEST_CASE_IN_SUITE(PlaneStrainIsotropicPlasticityAs3D, KratosConstitutiveLawsFastSuite)
{
    CheckFamily("SmallStrainIsotropicPlasticity", "PlaneStrain", 23);
}

KRATOS_TEST_CASE_IN_SUITE(PlaneStrainKinematicPlasticityAs3D, KratosConstitutiveLawsFastSuite)
{
    CheckFamily("SmallStrainKinematicPlasticityP", "PlaneStrain", 23);
}

KRATOS_TEST_CASE_IN_SUITE(PlaneStrainIsotropicDamageAs3D, KratosConstitutiveLawsFastSuite)
{
    CheckFamily("SmallStrainIsotropicDamage", "PlaneStrain", 7);
}

KRATOS_TEST_CASE_IN_SUITE(PlaneStrainThermalIsotropicDamageAs3D, KratosConstitutiveLawsFastSuite)
{
    for (const double temperature : {0.0, 20.0, -20.0}) {
        CheckFamily("SmallStrainThermalIsotropicDamage", "PlaneStrain", 7, temperature);
    }
}

KRATOS_TEST_CASE_IN_SUITE(PlaneStrainDplusDminusDamageAs3D, KratosConstitutiveLawsFastSuite)
{
    CheckFamily("SmallStrainDplusDminusDamage", "2D", 47);
}

KRATOS_TEST_CASE_IN_SUITE(PlaneStrainOrthotropicDamageAs3D, KratosConstitutiveLawsFastSuite)
{
    CheckFamily("SmallStrainOrthotropicDamage", "2D", 7);
}

/**
* Check that the law with the old misspelled name is available
*/
KRATOS_TEST_CASE_IN_SUITE(PlaneStrainKinematicPlasticityOldName, KratosConstitutiveLawsFastSuite)
{
    const auto& r_law = KratosComponents<ConstitutiveLaw>::Get("SmallStrainKinematicPlasticityPlaneStrainVonMisesVonMises");
    const auto& r_old_name_law = KratosComponents<ConstitutiveLaw>::Get("SmallStrainKinematicPlasticitypePlaneStrainVonMisesVonMises");
    KRATOS_EXPECT_EQ(&r_law, &r_old_name_law);
}

/**
* Check the initial strain and stress, which are given with three components in plane strain
*/
KRATOS_TEST_CASE_IN_SUITE(PlaneStrainInitialState, KratosConstitutiveLawsFastSuite)
{
    Model model;
    for (const std::string name : LawNames) {
        const std::string plane_strain = name.find("2D") != std::string::npos ? "2D" : "PlaneStrain";
        std::string name_3d = name;
        name_3d.replace(name.find(plane_strain), plane_strain.size(), "3D");
        PlaneStrainTester law(name, model);
        PlaneStrainTester law_3d(name_3d, model);
        for (auto p_tester : {&law, &law_3d}) {
            const std::size_t size = p_tester->mpLaw->GetStrainSize();
            Vector initial_strain = ZeroVector(size), initial_stress = ZeroVector(size);
            for (std::size_t i = 0; i < 3; ++i) {
                initial_strain[p_tester->Component(i)] = 1.0e-4 * (i + 1);
                initial_stress[p_tester->Component(i)] = 0.1 * (i + 1);
            }
            p_tester->mpLaw->SetInitialState(Kratos::make_intrusive<InitialState>(initial_strain, initial_stress));
        }
        for (const auto& r_strain : CreateStrainPath()) {
            law.Calculate(r_strain);
            law_3d.Calculate(r_strain);
            CheckSameResults(law, law_3d, name);
        }
    }
}

/**
* Check that the clones and the restored laws continue with the same results, and are independent of the original one
*/
KRATOS_TEST_CASE_IN_SUITE(PlaneStrainCloneAndSerialization, KratosConstitutiveLawsFastSuite)
{
    Model model;
    for (const std::string name : LawNames) {
        PlaneStrainTester law(name, model);
        const auto path = CreateStrainPath();
        const std::size_t half = path.size() / 2;
        for (std::size_t i = 0; i < half; ++i) {
            law.Calculate(path[i]);
        }

        Model copies_model;
        PlaneStrainTester clone(name, copies_model);
        clone.mpLaw = law.mpLaw->Clone();

        StreamSerializer serializer;
        serializer.save("Law", law.mpLaw);
        ConstitutiveLaw::Pointer p_restored_law;
        serializer.load("Law", p_restored_law);
        Model restored_model;
        PlaneStrainTester restored(name, restored_model);
        restored.mpLaw = p_restored_law;

        for (std::size_t i = half; i < path.size(); ++i) {
            law.Calculate(path[i]);
            clone.Calculate(path[i]);
            restored.Calculate(path[i]);
            CheckSameResults(clone, law, name + " clone");
            CheckSameResults(restored, law, name + " restored");
        }
    }
}

/**
* Check the sizes of the outputs, and that the state can be transferred with INTERNAL_VARIABLES
*/
KRATOS_TEST_CASE_IN_SUITE(PlaneStrainOutputs, KratosConstitutiveLawsFastSuite)
{
    Model model;
    const std::string name = "PlasticityPlaneStrainVonMisesVonMises";
    PlaneStrainTester law("SmallStrainIsotropic" + name, model);
    for (const auto& r_strain : CreateStrainPath()) {
        law.Calculate(r_strain);
    }

    Vector plastic_strain, internal_variables;
    Matrix plastic_strain_tensor;
    law.mpLaw->GetValue(PLASTIC_STRAIN_VECTOR, plastic_strain);
    law.mpLaw->GetValue(PLASTIC_STRAIN_TENSOR, plastic_strain_tensor);
    law.mpLaw->GetValue(INTERNAL_VARIABLES, internal_variables);
    KRATOS_EXPECT_EQ(plastic_strain.size(), 3);
    KRATOS_EXPECT_EQ(plastic_strain_tensor.size1(), 2);
    KRATOS_EXPECT_NEAR(plastic_strain_tensor(0, 1), 0.5 * plastic_strain[2], 1.0e-16);
    KRATOS_EXPECT_EQ(internal_variables.size(), 7);
    KRATOS_EXPECT_NEAR(internal_variables[1] + internal_variables[2] + internal_variables[3], 0.0, 1.0e-12); // Von Mises keeps the volume
    KRATOS_EXPECT_GT(std::abs(internal_variables[3]), 1.0e-4);

    // Only the in-plane components are modified
    Vector new_plastic_strain = 2.0 * plastic_strain, new_internal_variables;
    law.mpLaw->SetValue(PLASTIC_STRAIN_VECTOR, new_plastic_strain, law.mProcessInfo);
    law.mpLaw->GetValue(INTERNAL_VARIABLES, new_internal_variables);
    KRATOS_EXPECT_NEAR(new_internal_variables[1], 2.0 * internal_variables[1], 1.0e-16);
    KRATOS_EXPECT_NEAR(new_internal_variables[3], internal_variables[3], 1.0e-16);
    law.mpLaw->SetValue(INTERNAL_VARIABLES, internal_variables, law.mProcessInfo);
    law.mpLaw->GetValue(PLASTIC_STRAIN_VECTOR, new_plastic_strain);
    KRATOS_EXPECT_VECTOR_NEAR(new_plastic_strain, plastic_strain, 1.0e-16);
}

} // namespace Kratos::Testing
