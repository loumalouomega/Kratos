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
#include <functional>
#include <random>

// External includes

// Project includes
#include "geometries/triangle_2d_3.h"
#include "includes/kratos_components.h"
#include "includes/process_info.h"
#include "includes/stream_serializer.h"
#include "utilities/math_utils.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_factory.h"
#include "custom_utilities/hyperelastic_invariants_utilities.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{

using Utilities = HyperElasticInvariantsUtilities;

const std::vector<ConstitutiveLaw::StressMeasure> StressMeasures{
    ConstitutiveLaw::StressMeasure_PK1, ConstitutiveLaw::StressMeasure_PK2,
    ConstitutiveLaw::StressMeasure_Kirchhoff, ConstitutiveLaw::StressMeasure_Cauchy};

/// The output of a constitutive law
struct Response
{
    Vector Strain;
    Vector Stress;
    Matrix Tangent;
};

/// Calls a function with the input of the constitutive law ready
template<class TFunction>
void CallLaw(
    ConstitutiveLaw& rLaw,
    const Properties& rProperties,
    const Matrix& rF,
    const bool UseProvidedStrain,
    Response& rResponse,
    TFunction&& rFunction
    )
{
    const std::size_t strain_size = rLaw.GetStrainSize();
    if (!UseProvidedStrain) rResponse.Strain = ZeroVector(strain_size);
    rResponse.Stress = ZeroVector(strain_size);
    rResponse.Tangent = ZeroMatrix(strain_size, strain_size);

    ConstitutiveLaw::Parameters values;
    values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, UseProvidedStrain);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    values.SetMaterialProperties(rProperties);
    values.SetDeformationGradientF(rF);
    values.SetDeterminantF(MathUtils<double>::Det(rF));
    values.SetStrainVector(rResponse.Strain);
    values.SetStressVector(rResponse.Stress);
    values.SetConstitutiveMatrix(rResponse.Tangent);
    rFunction(values);
}

Response CalculateResponse(
    ConstitutiveLaw& rLaw,
    const Properties& rProperties,
    const Matrix& rF,
    const ConstitutiveLaw::StressMeasure Measure = ConstitutiveLaw::StressMeasure_PK2
    )
{
    Response response;
    CallLaw(rLaw, rProperties, rF, false, response, [&](ConstitutiveLaw::Parameters& rValues) {rLaw.CalculateMaterialResponse(rValues, Measure);});
    return response;
}

Response CalculateResponseFromStrain(
    ConstitutiveLaw& rLaw,
    const Properties& rProperties,
    const Vector& rStrain
    )
{
    Response response;
    response.Strain = rStrain;
    const std::size_t dimension = rLaw.WorkingSpaceDimension();
    CallLaw(rLaw, rProperties, IdentityMatrix(dimension), true, response, [&](ConstitutiveLaw::Parameters& rValues) {rLaw.CalculateMaterialResponsePK2(rValues);});
    return response;
}

template<class TValueType>
TValueType CalculateValue(
    ConstitutiveLaw& rLaw,
    const Properties& rProperties,
    const Matrix& rF,
    const Variable<TValueType>& rVariable
    )
{
    Response response;
    TValueType value{};
    CallLaw(rLaw, rProperties, rF, false, response, [&](ConstitutiveLaw::Parameters& rValues) {rLaw.CalculateValue(rValues, rVariable, value);});
    return value;
}

/// Reproducible random deformation gradients, with determinants between 0.5 and 2.0
class RandomDeformation
{
public:
    double Number(const double Min, const double Max)
    {
        // Not a std distribution, their output depends on the implementation of the standard library
        return Min + (Max - Min) * static_cast<double>(mGenerator()) / static_cast<double>(std::mt19937::max());
    }

    Matrix DeformationGradient(const std::size_t Dimension, const double Amplitude = 0.4)
    {
        while (true) {
            Matrix f = IdentityMatrix(Dimension);
            for (std::size_t i = 0; i < Dimension; ++i) {
                for (std::size_t j = 0; j < Dimension; ++j) {
                    f(i, j) += Number(-Amplitude, Amplitude);
                }
            }
            const double det_f = MathUtils<double>::Det(f);
            if (det_f >= 0.5 && det_f <= 2.0) return f;
        }
    }

private:
    std::mt19937 mGenerator{12345};
};

ConstitutiveLaw::Pointer CreateLaw(const std::string& rName)
{
    return KratosComponents<ConstitutiveLaw>::Get(rName).Clone();
}

Properties YoungPoissonProperties()
{
    Properties properties;
    properties.SetValue(YOUNG_MODULUS, 210.0);
    properties.SetValue(POISSON_RATIO, 0.3);
    return properties;
}

/// The shear modulus of YoungPoissonProperties, used to scale the tolerances
constexpr double ReferenceModulus = 210.0 / 2.6;

/// Compares with a tolerance relative to the largest component, with a minimum scale
void ExpectNear(const Vector& rValue, const Vector& rReference, const double Tolerance, const double MinimumScale)
{
    KRATOS_EXPECT_EQ(rValue.size(), rReference.size());
    KRATOS_EXPECT_VECTOR_NEAR(rValue, rReference, Tolerance * std::max(norm_inf(rReference), MinimumScale));
}

void ExpectNear(const Matrix& rValue, const Matrix& rReference, const double Tolerance, const double MinimumScale)
{
    KRATOS_EXPECT_EQ(rValue.size1(), rReference.size1());
    KRATOS_EXPECT_EQ(rValue.size2(), rReference.size2());
    double scale = MinimumScale;
    for (std::size_t i = 0; i < rReference.size1(); ++i) {
        for (std::size_t j = 0; j < rReference.size2(); ++j) {
            scale = std::max(scale, std::abs(rReference(i, j)));
        }
    }
    KRATOS_EXPECT_MATRIX_NEAR(rValue, rReference, Tolerance * scale);
}

/// The Almansi strain e = 0.5 (I - (F F^T)^-1)
Vector ReferenceAlmansiStrain(const Matrix& rF)
{
    const std::size_t dimension = rF.size1();
    Matrix inverse_b(dimension, dimension);
    double det_b;
    MathUtils<double>::InvertMatrix(prod(rF, trans(rF)), inverse_b, det_b);
    const Matrix almansi = 0.5 * (IdentityMatrix(dimension) - inverse_b);
    return MathUtils<double>::StrainTensorToVector(almansi, dimension == 2 ? 3 : 6);
}

/// Checks a generic law against one of the laws written by hand
void CompareWithExistingLaw(
    const std::string& rGenericName,
    const std::string& rExistingName,
    const bool CompareSpatialStrain
    )
{
    const auto p_generic = CreateLaw(rGenericName);
    const auto p_existing = CreateLaw(rExistingName);
    const auto properties = YoungPoissonProperties();
    constexpr double tolerance = 1.0e-12;

    RandomDeformation random;
    for (std::size_t sample = 0; sample < 50; ++sample) {
        const Matrix f = random.DeformationGradient(p_generic->WorkingSpaceDimension());
        for (const auto measure : StressMeasures) {
            const auto generic = CalculateResponse(*p_generic, properties, f, measure);
            const auto existing = CalculateResponse(*p_existing, properties, f, measure);
            ExpectNear(generic.Stress, existing.Stress, tolerance, ReferenceModulus);
            ExpectNear(generic.Tangent, existing.Tangent, tolerance, ReferenceModulus);
            if (CompareSpatialStrain || measure == ConstitutiveLaw::StressMeasure_PK1 || measure == ConstitutiveLaw::StressMeasure_PK2) {
                ExpectNear(generic.Strain, existing.Strain, tolerance, 1.0);
            }
        }

        for (const auto* p_variable : {&GREEN_LAGRANGE_STRAIN_VECTOR, &ALMANSI_STRAIN_VECTOR}) {
            ExpectNear(CalculateValue(*p_generic, properties, f, *p_variable), CalculateValue(*p_existing, properties, f, *p_variable), tolerance, 1.0);
        }
        for (const auto* p_variable : {&PK2_STRESS_VECTOR, &KIRCHHOFF_STRESS_VECTOR, &CAUCHY_STRESS_VECTOR}) {
            ExpectNear(CalculateValue(*p_generic, properties, f, *p_variable), CalculateValue(*p_existing, properties, f, *p_variable), tolerance, ReferenceModulus);
        }
        ExpectNear(CalculateValue(*p_generic, properties, f, CONSTITUTIVE_MATRIX_PK2), CalculateValue(*p_existing, properties, f, CONSTITUTIVE_MATRIX_PK2), tolerance, ReferenceModulus);
    }
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticNeoHookeanClosedForm, KratosConstitutiveLawsFastSuite)
{
    // S = mu I + (lambda ln(J) - mu) C^-1, CC = lambda C^-1 x C^-1 + 2 (mu - lambda ln(J)) C^-1 o C^-1
    const auto properties = YoungPoissonProperties();
    const double mu = 210.0 / 2.6;
    const double lambda = 210.0 * 0.3 / (1.3 * 0.4);
    const auto p_law = CreateLaw("GenericHyperElasticNeoHookean3DLaw");

    RandomDeformation random;
    for (std::size_t sample = 0; sample < 50; ++sample) {
        const Matrix f = random.DeformationGradient(3);
        const double log_j = std::log(MathUtils<double>::Det(f));
        const Matrix c = prod(trans(f), f);
        Matrix inverse_c(3, 3);
        double det_c;
        MathUtils<double>::InvertMatrix(c, inverse_c, det_c);

        Vector stress(6);
        Matrix tangent(6, 6);
        for (std::size_t k = 0; k < 6; ++k) {
            const std::size_t i = Utilities::VoigtIndexes[k][0];
            const std::size_t j = Utilities::VoigtIndexes[k][1];
            stress[k] = (i == j ? mu : 0.0) + (lambda * log_j - mu) * inverse_c(i, j);
            for (std::size_t l = 0; l < 6; ++l) {
                const std::size_t m = Utilities::VoigtIndexes[l][0];
                const std::size_t n = Utilities::VoigtIndexes[l][1];
                tangent(k, l) = lambda * inverse_c(i, j) * inverse_c(m, n)
                              + (mu - lambda * log_j) * (inverse_c(i, m) * inverse_c(j, n) + inverse_c(i, n) * inverse_c(j, m));
            }
        }

        const auto response = CalculateResponse(*p_law, properties, f);
        ExpectNear(response.Stress, stress, 1.0e-12, ReferenceModulus);
        ExpectNear(response.Tangent, tangent, 1.0e-12, ReferenceModulus);

        const double energy = 0.5 * mu * (c(0, 0) + c(1, 1) + c(2, 2) - 3.0) - mu * log_j + 0.5 * lambda * log_j * log_j;
        KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), energy, 1.0e-12 * std::max(energy, ReferenceModulus));
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticSaintVenantKirchhoffClosedForm, KratosConstitutiveLawsFastSuite)
{
    // W = lambda/2 tr(E)^2 + mu tr(E^2). KirchhoffSaintVenant3DLaw has a different strain energy, which is not the
    // potential of its stress, so the reference is computed here
    const auto properties = YoungPoissonProperties();
    const double mu = 210.0 / 2.6;
    const double lambda = 210.0 * 0.3 / (1.3 * 0.4);
    const auto p_law = CreateLaw("GenericHyperElasticSaintVenantKirchhoff3DLaw");

    RandomDeformation random;
    for (std::size_t sample = 0; sample < 50; ++sample) {
        const Matrix f = random.DeformationGradient(3);
        const Matrix strain = 0.5 * (prod(trans(f), f) - IdentityMatrix(3));
        const Matrix strain_square = prod(strain, strain);
        const double trace = strain(0, 0) + strain(1, 1) + strain(2, 2);
        const double trace_square = strain_square(0, 0) + strain_square(1, 1) + strain_square(2, 2);
        const double energy = 0.5 * lambda * trace * trace + mu * trace_square;
        KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), energy, 1.0e-12 * std::max(energy, ReferenceModulus));

        const Matrix stress = lambda * trace * IdentityMatrix(3) + 2.0 * mu * strain;
        ExpectNear(CalculateValue(*p_law, properties, f, PK2_STRESS_VECTOR), MathUtils<double>::StressTensorToVector(stress, 6), 1.0e-12, ReferenceModulus);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticNeoHookeanMatchesExistingLaws, KratosConstitutiveLawsFastSuite)
{
    CompareWithExistingLaw("GenericHyperElasticNeoHookean3DLaw", "HyperElastic3DLaw", true);
    CompareWithExistingLaw("GenericHyperElasticNeoHookeanPlaneStrain2DLaw", "HyperElasticPlaneStrain2DLaw", true);

    // The strain energy and the Kirchhoff constitutive matrix. The strain energy of the plane strain law is different,
    // it is computed as -mu/2 in the undeformed configuration
    const auto p_generic = CreateLaw("GenericHyperElasticNeoHookean3DLaw");
    const auto p_existing = CreateLaw("HyperElastic3DLaw");
    const auto properties = YoungPoissonProperties();
    RandomDeformation random;
    for (std::size_t sample = 0; sample < 50; ++sample) {
        const Matrix f = random.DeformationGradient(3);
        const double energy = CalculateValue(*p_existing, properties, f, STRAIN_ENERGY);
        KRATOS_EXPECT_NEAR(CalculateValue(*p_generic, properties, f, STRAIN_ENERGY), energy, 1.0e-12 * std::max(energy, ReferenceModulus));
        ExpectNear(CalculateValue(*p_generic, properties, f, CONSTITUTIVE_MATRIX_KIRCHHOFF), CalculateValue(*p_existing, properties, f, CONSTITUTIVE_MATRIX_KIRCHHOFF), 1.0e-12, ReferenceModulus);
        ExpectNear(CalculateValue(*p_generic, properties, f, HENCKY_STRAIN_VECTOR), CalculateValue(*p_existing, properties, f, HENCKY_STRAIN_VECTOR), 1.0e-12, 1.0);
        ExpectNear(CalculateValue(*p_generic, properties, f, BIOT_STRAIN_VECTOR), CalculateValue(*p_existing, properties, f, BIOT_STRAIN_VECTOR), 1.0e-12, 1.0);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticSaintVenantKirchhoffMatchesExistingLaws, KratosConstitutiveLawsFastSuite)
{
    // The existing laws return the Green-Lagrange strain in the Kirchhoff and Cauchy responses if the stress is requested
    CompareWithExistingLaw("GenericHyperElasticSaintVenantKirchhoff3DLaw", "KirchhoffSaintVenant3DLaw", false);
    CompareWithExistingLaw("GenericHyperElasticSaintVenantKirchhoffPlaneStrain2DLaw", "KirchhoffSaintVenantPlaneStrain2DLaw", false);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticStrainMeasures, KratosConstitutiveLawsFastSuite)
{
    const auto properties = YoungPoissonProperties();
    RandomDeformation random;
    for (const std::string name : {"GenericHyperElasticSaintVenantKirchhoff", "GenericHyperElasticNeoHookean"}) {
        for (const std::string law_type : {"3DLaw", "PlaneStrain2DLaw"}) {
            const auto p_law = CreateLaw(name + law_type);
            const std::size_t dimension = p_law->WorkingSpaceDimension();
            const std::size_t strain_size = p_law->GetStrainSize();
            const Matrix f = random.DeformationGradient(dimension);
            const Matrix green_lagrange_tensor = 0.5 * (prod(trans(f), f) - IdentityMatrix(dimension));
            const Vector green_lagrange = MathUtils<double>::StrainTensorToVector(green_lagrange_tensor, strain_size);
            const Vector almansi = ReferenceAlmansiStrain(f);

            // The strain written by each response, also when it is the only thing requested
            for (const bool compute_stress : {true, false}) {
                for (const auto measure : StressMeasures) {
                    Response response;
                    CallLaw(*p_law, properties, f, false, response, [&](ConstitutiveLaw::Parameters& rValues) {
                        rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, compute_stress);
                        rValues.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
                        p_law->CalculateMaterialResponse(rValues, measure);
                    });
                    const bool is_spatial = measure == ConstitutiveLaw::StressMeasure_Kirchhoff || measure == ConstitutiveLaw::StressMeasure_Cauchy;
                    KRATOS_EXPECT_VECTOR_NEAR(response.Strain, (is_spatial ? almansi : green_lagrange), 1.0e-14);
                    KRATOS_EXPECT_NEAR(norm_frobenius(response.Tangent), 0.0, 0.0);
                    if (!compute_stress) {
                        KRATOS_EXPECT_NEAR(norm_2(response.Stress), 0.0, 0.0);
                    }
                }
            }

            KRATOS_EXPECT_VECTOR_NEAR(CalculateValue(*p_law, properties, f, GREEN_LAGRANGE_STRAIN_VECTOR), green_lagrange, 1.0e-14);
            KRATOS_EXPECT_VECTOR_NEAR(CalculateValue(*p_law, properties, f, ALMANSI_STRAIN_VECTOR), almansi, 1.0e-14);
            KRATOS_EXPECT_MATRIX_NEAR(CalculateValue(*p_law, properties, f, GREEN_LAGRANGE_STRAIN_TENSOR), green_lagrange_tensor, 1.0e-14);
            KRATOS_EXPECT_MATRIX_NEAR(CalculateValue(*p_law, properties, f, ALMANSI_STRAIN_TENSOR), MathUtils<double>::StrainVectorToTensor(almansi), 1.0e-14);

            // The response must be the same when the strain is provided by the element, and the strain is not modified
            for (const auto measure : StressMeasures) {
                const auto reference = CalculateResponse(*p_law, properties, f, measure);
                Response response;
                response.Strain = green_lagrange;
                CallLaw(*p_law, properties, f, true, response, [&](ConstitutiveLaw::Parameters& rValues) {p_law->CalculateMaterialResponse(rValues, measure);});
                KRATOS_EXPECT_VECTOR_NEAR(response.Strain, green_lagrange, 0.0);
                ExpectNear(response.Stress, reference.Stress, 1.0e-12, ReferenceModulus);
                ExpectNear(response.Tangent, reference.Tangent, 1.0e-12, ReferenceModulus);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticSmallStrainAccuracy, KratosConstitutiveLawsFastSuite)
{
    // J - 1 must be computed without cancellation errors, computing first J the error would be around 1.0e-16
    Matrix f = IdentityMatrix(3);
    f(0, 0) += 1.0e-9;
    Utilities::KinematicVariables kinematics;
    noalias(kinematics.F) = f;
    Utilities::CalculateKinematicsFromDeformationGradient(kinematics);
    KRATOS_EXPECT_NEAR(kinematics.JMinusOne, f(0, 0) - 1.0, 1.0e-24);
    kinematics.JMinusOne = 0.0;
    Utilities::CalculateKinematicsFromStrain(kinematics);
    KRATOS_EXPECT_NEAR(kinematics.JMinusOne, f(0, 0) - 1.0, 1.0e-24);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticInterface, KratosConstitutiveLawsFastSuite)
{
    const auto properties = YoungPoissonProperties();
    RandomDeformation random;

#define KRATOS_REGISTERED_NAME(TPotentialName) #TPotentialName,
    const std::vector<std::string> potentials{KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_REGISTERED_NAME)};
#undef KRATOS_REGISTERED_NAME

    for (const auto& r_potential : potentials) {
        for (const std::string law_type : {"3D", "PlaneStrain2D"}) {
            const std::string name = "GenericHyperElastic" + r_potential + law_type + "Law";
            const auto p_law = CreateLaw(name);

            // Features
            ConstitutiveLaw::Features features;
            p_law->GetLawFeatures(features);
            KRATOS_EXPECT_TRUE(features.mOptions.Is(ConstitutiveLaw::FINITE_STRAINS));
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::THREE_DIMENSIONAL_LAW), law_type == "3D");
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::PLANE_STRAIN_LAW), law_type == "PlaneStrain2D");
            KRATOS_EXPECT_EQ(features.mStrainSize, p_law->GetStrainSize());
            KRATOS_EXPECT_EQ(features.mSpaceDimension, p_law->WorkingSpaceDimension());
            KRATOS_EXPECT_EQ(features.mStrainMeasures.size(), 2);

            // The clone and the factory preserve the type
            const auto p_clone = p_law->Clone();
            KRATOS_EXPECT_TRUE(typeid(*p_clone) == typeid(*p_law));
            Kratos::Parameters factory_parameters(R"({"name" : "HyperElasticFactory"})");
            factory_parameters.AddString("potential", r_potential);
            if (law_type != "3D") factory_parameters.AddString("law_type", law_type);
            const auto p_from_factory = KratosComponents<ConstitutiveLaw>::Get("HyperElasticFactory").Create(factory_parameters);
            KRATOS_EXPECT_TRUE(typeid(*p_from_factory) == typeid(*p_law));

            // Serialization
            StreamSerializer serializer;
            serializer.save("Law", p_law);
            ConstitutiveLaw::Pointer p_loaded;
            serializer.load("Law", p_loaded);
            KRATOS_EXPECT_TRUE(typeid(*p_loaded) == typeid(*p_law));
        }
    }

    // Inadmissible deformation
    const auto p_law = CreateLaw("GenericHyperElasticNeoHookean3DLaw");
    Matrix f = IdentityMatrix(3);
    f(0, 0) = -0.5;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(CalculateResponse(*p_law, properties, f), "The determinant of the deformation gradient is not positive");
    Vector strain = ZeroVector(6);
    strain[0] = -0.6;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(CalculateResponseFromStrain(*p_law, properties, strain), "The determinant of the right Cauchy-Green tensor is not positive");

    // Check
    const Geometry<Node> geometry;
    const ProcessInfo process_info;
    KRATOS_EXPECT_EQ(p_law->Check(properties, geometry, process_info), 0);
    Properties wrong_properties;
    wrong_properties.SetValue(YOUNG_MODULUS, 210.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(wrong_properties, geometry, process_info), "POISSON_RATIO is not defined for the NeoHookean potential");
    wrong_properties.SetValue(POISSON_RATIO, 0.5);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(wrong_properties, geometry, process_info), "POISSON_RATIO must be < 0.5");
}

} // namespace Kratos::Testing
