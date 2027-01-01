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
#include "containers/model.h"
#include "geometries/triangle_2d_3.h"
#include "includes/kratos_components.h"
#include "includes/process_info.h"
#include "includes/stream_serializer.h"
#include "includes/table_accessor.h"
#include "utilities/math_utils.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_law_plane_stress_2d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_spectral_law_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/hyper_elastic_factory.h"
#include "custom_constitutive/thermal/finite_strains/hyperelasticity/generic_thermal_hyper_elastic_law_3d.h"
#include "custom_utilities/hyperelastic_invariants_utilities.h"
#include "custom_utilities/tangent_operator_calculator_utility.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{

using Utilities = HyperElasticInvariantsUtilities;

const std::vector<ConstitutiveLaw::StressMeasure> StressMeasures{
    ConstitutiveLaw::StressMeasure_PK1, ConstitutiveLaw::StressMeasure_PK2,
    ConstitutiveLaw::StressMeasure_Kirchhoff, ConstitutiveLaw::StressMeasure_Cauchy};

const std::vector<std::string> LawTypes{"3D", "PlaneStrain2D", "PlaneStress2D", "Axisymmetric2D"};

/// The output of a constitutive law
struct Response
{
    Vector Strain;
    Vector Stress;
    Matrix Tangent;
};

/// The temperature given to the thermal laws in the calls to the constitutive law, while the object exists
class ThermalState
{
public:
    explicit ThermalState(const double Temperature)
    {
        auto& r_model_part = mModel.CreateModelPart("Main");
        r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
        const auto p_node_1 = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
        const auto p_node_2 = r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
        const auto p_node_3 = r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
        mpGeometry = Kratos::make_shared<Triangle2D3<Node>>(p_node_1, p_node_2, p_node_3);
        mShapeFunctions[0] = 0.5;
        mShapeFunctions[1] = 0.3;
        mShapeFunctions[2] = 0.2;
        SetTemperature(Temperature);
        mpCurrent = this;
    }

    ThermalState(const ThermalState& rOther) = delete;

    ~ThermalState()
    {
        mpCurrent = nullptr;
    }

    /// The nodal values are different, but they give the temperature in the integration point
    void SetTemperature(const double Temperature)
    {
        (*mpGeometry)[0].FastGetSolutionStepValue(TEMPERATURE) = Temperature + 4.0;
        (*mpGeometry)[1].FastGetSolutionStepValue(TEMPERATURE) = Temperature - 2.0;
        (*mpGeometry)[2].FastGetSolutionStepValue(TEMPERATURE) = Temperature - 7.0;
    }

    Geometry<Node>& GetGeometry()
    {
        return *mpGeometry;
    }

    ConstitutiveLaw::Pointer CreateLaw(const std::string& rName, const Properties& rProperties) const
    {
        const auto p_law = KratosComponents<ConstitutiveLaw>::Get(rName).Clone();
        p_law->InitializeMaterial(rProperties, *mpGeometry, mShapeFunctions);
        return p_law;
    }

    static void SetValues(ConstitutiveLaw::Parameters& rValues)
    {
        if (mpCurrent) {
            rValues.SetElementGeometry(*mpCurrent->mpGeometry);
            rValues.SetShapeFunctionsValues(mpCurrent->mShapeFunctions);
            rValues.SetProcessInfo(mpCurrent->mProcessInfo);
        }
    }

private:
    inline static const ThermalState* mpCurrent = nullptr;
    Model mModel;
    Geometry<Node>::Pointer mpGeometry;
    Vector mShapeFunctions = Vector(3);
    ProcessInfo mProcessInfo;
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
    ThermalState::SetValues(values);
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

    /// The deformation gradient that the elements give to the law, which is 3x3 for the axisymmetric ones
    Matrix DeformationGradient(ConstitutiveLaw& rLaw)
    {
        const Matrix f = DeformationGradient(rLaw.WorkingSpaceDimension());
        if (rLaw.GetStrainSize() != 4) return f;
        Matrix axisymmetric_f = IdentityMatrix(3);
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t j = 0; j < 2; ++j) {
                axisymmetric_f(i, j) = f(i, j);
            }
        }
        axisymmetric_f(2, 2) = Number(0.8, 1.25);
        return axisymmetric_f;
    }

    Matrix Rotation()
    {
        // Product of three rotations around the axes
        Matrix rotation = IdentityMatrix(3);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const double angle = Number(-3.0, 3.0);
            const std::size_t i = (axis + 1) % 3;
            const std::size_t j = (axis + 2) % 3;
            Matrix axis_rotation = IdentityMatrix(3);
            axis_rotation(i, i) = axis_rotation(j, j) = std::cos(angle);
            axis_rotation(i, j) = -std::sin(angle);
            axis_rotation(j, i) = std::sin(angle);
            rotation = Matrix(prod(axis_rotation, rotation));
        }
        return rotation;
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
    const Properties& rGenericProperties = YoungPoissonProperties()
    )
{
    const auto p_generic = CreateLaw(rGenericName);
    const auto p_existing = CreateLaw(rExistingName);
    const auto existing_properties = YoungPoissonProperties();
    constexpr double tolerance = 1.0e-12;

    RandomDeformation random;
    for (std::size_t sample = 0; sample < 50; ++sample) {
        const Matrix f = random.DeformationGradient(p_generic->WorkingSpaceDimension());
        for (const auto measure : StressMeasures) {
            const auto generic = CalculateResponse(*p_generic, rGenericProperties, f, measure);
            const auto existing = CalculateResponse(*p_existing, existing_properties, f, measure);
            ExpectNear(generic.Stress, existing.Stress, tolerance, ReferenceModulus);
            ExpectNear(generic.Tangent, existing.Tangent, tolerance, ReferenceModulus);
            ExpectNear(generic.Strain, existing.Strain, tolerance, 1.0);
        }

        for (const auto* p_variable : {&GREEN_LAGRANGE_STRAIN_VECTOR, &ALMANSI_STRAIN_VECTOR}) {
            ExpectNear(CalculateValue(*p_generic, rGenericProperties, f, *p_variable), CalculateValue(*p_existing, existing_properties, f, *p_variable), tolerance, 1.0);
        }
        for (const auto* p_variable : {&PK2_STRESS_VECTOR, &KIRCHHOFF_STRESS_VECTOR, &CAUCHY_STRESS_VECTOR}) {
            ExpectNear(CalculateValue(*p_generic, rGenericProperties, f, *p_variable), CalculateValue(*p_existing, existing_properties, f, *p_variable), tolerance, ReferenceModulus);
        }
        for (const auto* p_variable : {&CONSTITUTIVE_MATRIX_PK2, &CONSTITUTIVE_MATRIX_KIRCHHOFF}) {
            ExpectNear(CalculateValue(*p_generic, rGenericProperties, f, *p_variable), CalculateValue(*p_existing, existing_properties, f, *p_variable), tolerance, ReferenceModulus);
        }
        const double energy = CalculateValue(*p_existing, existing_properties, f, STRAIN_ENERGY);
        KRATOS_EXPECT_NEAR(CalculateValue(*p_generic, rGenericProperties, f, STRAIN_ENERGY), energy, tolerance * std::max(energy, ReferenceModulus));
    }
}

/// The potentials with their initial moduli for the properties of the tests
struct PotentialData
{
    std::string Name;
    double ShearModulus;
    double BulkModulus;
};

array_1d<double, 3> Direction(const double X, const double Y, const double Z)
{
    array_1d<double, 3> direction;
    direction[0] = X;
    direction[1] = Y;
    direction[2] = Z;
    return direction;
}

/// Properties with the parameters of all the potentials
Properties AllProperties()
{
    auto properties = YoungPoissonProperties();
    properties.SetValue(C10, 30.0);
    properties.SetValue(C01, 12.0);
    properties.SetValue(C20, -2.0);
    properties.SetValue(C30, 0.8);
    properties.SetValue(SHEAR_MODULUS, 80.0);
    properties.SetValue(GENT_JM, 20.0);
    properties.SetValue(ARRUDA_BOYCE_LOCKING_STRETCH, 2.0);
    properties.SetValue(BULK_MODULUS, 400.0);
    properties.SetValue(HGO_K1, 25.0);
    properties.SetValue(HGO_K2, 0.6);
    Vector ogden_mu(3), ogden_alpha(3);
    ogden_mu[0] = 50.0;
    ogden_mu[1] = 8.0;
    ogden_mu[2] = 12.0;
    ogden_alpha[0] = 1.3;
    ogden_alpha[1] = 5.0;
    ogden_alpha[2] = -2.0;
    properties.SetValue(OGDEN_MU, ogden_mu);
    properties.SetValue(OGDEN_ALPHA, ogden_alpha);
    properties.SetValue(FIBER_DIRECTION_1, Direction(std::cos(0.7), std::sin(0.7), 0.0));
    properties.SetValue(FIBER_DIRECTION_2, Direction(std::cos(0.7), -std::sin(0.7), 0.0));
    return properties;
}

std::vector<PotentialData> AllPotentials()
{
    const auto properties = AllProperties();
    std::vector<PotentialData> data;
#define KRATOS_ADD_POTENTIAL_DATA(TPotentialName, TBaseLaw) {                                                    \
        const auto parameters = TPotentialName##Potential::GetParameters(properties);                            \
        data.push_back({#TPotentialName, TPotentialName##Potential::InitialShearModulus(parameters), TPotentialName##Potential::InitialBulkModulus(parameters)}); \
    }
    KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_ADD_POTENTIAL_DATA)
#undef KRATOS_ADD_POTENTIAL_DATA
    return data;
}

/// Fourth order central difference
template<class TFunction>
auto NumericalDerivative(TFunction&& rFunction, const double Step)
{
    return (8.0 * (rFunction(Step) - rFunction(-Step)) - (rFunction(2.0 * Step) - rFunction(-2.0 * Step))) / (12.0 * Step);
}

/// The PK2 stress as S = F^-1 dW/dF
Vector NumericalStress(ConstitutiveLaw& rLaw, const Properties& rProperties, const Matrix& rF)
{
    const std::size_t dimension = rF.size1();
    Matrix pk1_stress(dimension, dimension);
    for (std::size_t i = 0; i < dimension; ++i) {
        for (std::size_t j = 0; j < dimension; ++j) {
            pk1_stress(i, j) = NumericalDerivative([&](const double Step) {
                Matrix f = rF;
                f(i, j) += Step;
                return CalculateValue(rLaw, rProperties, f, STRAIN_ENERGY);
            }, 1.0e-3);
        }
    }
    Matrix inverse_f(dimension, dimension);
    double det_f;
    MathUtils<double>::InvertMatrix(rF, inverse_f, det_f);
    return MathUtils<double>::StressTensorToVector(prod(inverse_f, pk1_stress), rLaw.GetStrainSize());
}

/// The material tangent as dS/dE
Matrix NumericalTangent(ConstitutiveLaw& rLaw, const Properties& rProperties, const Vector& rStrain)
{
    const std::size_t strain_size = rStrain.size();
    Matrix tangent(strain_size, strain_size);
    for (std::size_t j = 0; j < strain_size; ++j) {
        const auto stress = [&](const double Step) {
            Vector strain = rStrain;
            strain[j] += Step;
            return Vector(CalculateResponseFromStrain(rLaw, rProperties, strain).Stress);
        };
        constexpr double step = 1.0e-4;
        const Vector stress_1 = stress(step) - stress(-step);
        const Vector stress_2 = stress(2.0 * step) - stress(-2.0 * step);
        for (std::size_t i = 0; i < strain_size; ++i) {
            tangent(i, j) = (8.0 * stress_1[i] - stress_2[i]) / (12.0 * step);
        }
    }
    return tangent;
}

/// Gives access to the 3D state computed by the plane stress law
template<class TBaseLaw>
class PlaneStressState : public GenericHyperElasticLawPlaneStress2D<typename TBaseLaw::PotentialType, TBaseLaw>
{
public:
    /// Returns the stretch of the thickness and the residual S33 computed by the 3D law
    std::pair<double, double> Calculate(const Properties& rProperties, const Matrix& rF)
    {
        typename TBaseLaw::KinematicVariables kinematics;
        typename TBaseLaw::VoigtVectorType stress;
        typename TBaseLaw::VoigtMatrixType constitutive_matrix;
        Response response;
        CallLaw(*this, rProperties, rF, false, response, [&](ConstitutiveLaw::Parameters& rValues) {
            this->CalculateKinematics(rValues, false, true, kinematics);
            TBaseLaw::CalculatePK2Response(kinematics, rValues, true, false, stress, constitutive_matrix);
        });
        return {kinematics.F(2, 2), stress[2]};
    }
};

/// Compares the plane stress law with the 3D one evaluated with the stretch of the thickness
void CheckPlaneStressResponse(
    ConstitutiveLaw& rLaw,
    ConstitutiveLaw& r3DLaw,
    const Properties& rProperties,
    const Matrix& rF,
    const double ThicknessStretch,
    const double ShearModulus
    )
{
    Matrix f_3d = IdentityMatrix(3);
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            f_3d(i, j) = rF(i, j);
        }
    }
    f_3d(2, 2) = ThicknessStretch;

    // The tolerance considers that the stress is very sensitive to the stretch when the material is almost incompressible
    const double tolerance = 1.0e-9 * ShearModulus;
    for (const auto measure : StressMeasures) {
        const auto response = CalculateResponse(rLaw, rProperties, rF, measure);
        const auto reference = CalculateResponse(r3DLaw, rProperties, f_3d, measure);
        // The Cauchy stress refers to the undeformed thickness
        const double factor = measure == ConstitutiveLaw::StressMeasure_Cauchy ? ThicknessStretch : 1.0;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t k = i < 2 ? i : 3;
            KRATOS_EXPECT_NEAR(response.Strain[i], reference.Strain[k], 1.0e-14);
            KRATOS_EXPECT_NEAR(response.Stress[i], factor * reference.Stress[k], tolerance);
        }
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
    // W = lambda/2 tr(E)^2 + mu tr(E^2)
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
    CompareWithExistingLaw("GenericHyperElasticNeoHookean3DLaw", "HyperElastic3DLaw");
    CompareWithExistingLaw("GenericHyperElasticNeoHookeanPlaneStrain2DLaw", "HyperElasticPlaneStrain2DLaw");

    // The other strain measures
    const auto p_generic = CreateLaw("GenericHyperElasticNeoHookean3DLaw");
    const auto p_existing = CreateLaw("HyperElastic3DLaw");
    const auto properties = YoungPoissonProperties();
    RandomDeformation random;
    for (std::size_t sample = 0; sample < 50; ++sample) {
        const Matrix f = random.DeformationGradient(3);
        ExpectNear(CalculateValue(*p_generic, properties, f, HENCKY_STRAIN_VECTOR), CalculateValue(*p_existing, properties, f, HENCKY_STRAIN_VECTOR), 1.0e-12, 1.0);
        ExpectNear(CalculateValue(*p_generic, properties, f, BIOT_STRAIN_VECTOR), CalculateValue(*p_existing, properties, f, BIOT_STRAIN_VECTOR), 1.0e-12, 1.0);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticSaintVenantKirchhoffMatchesExistingLaws, KratosConstitutiveLawsFastSuite)
{
    CompareWithExistingLaw("GenericHyperElasticSaintVenantKirchhoff3DLaw", "KirchhoffSaintVenant3DLaw");
    CompareWithExistingLaw("GenericHyperElasticSaintVenantKirchhoffPlaneStrain2DLaw", "KirchhoffSaintVenantPlaneStrain2DLaw");
    CompareWithExistingLaw("GenericHyperElasticSaintVenantKirchhoffPlaneStress2DLaw", "KirchhoffSaintVenantPlaneStress2DLaw");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticStrainMeasures, KratosConstitutiveLawsFastSuite)
{
    const auto properties = YoungPoissonProperties();
    RandomDeformation random;
    for (const std::string name : {"GenericHyperElasticSaintVenantKirchhoff", "GenericHyperElasticNeoHookean"}) {
        for (const std::string r_law_type : {"3DLaw", "PlaneStrain2DLaw"}) {
            const auto p_law = CreateLaw(name + r_law_type);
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

#define KRATOS_REGISTERED_NAME(TPotentialName, TBaseLaw) #TPotentialName,
    const std::vector<std::string> potentials{KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_REGISTERED_NAME)};
#undef KRATOS_REGISTERED_NAME

    for (const auto& r_potential : potentials) {
        for (std::size_t i = 0; i < 2 * LawTypes.size(); ++i) {
            const auto& r_law_type = LawTypes[i / 2];
            const bool is_thermal = i % 2 == 1;
            const std::string name = (is_thermal ? "GenericThermalHyperElastic" : "GenericHyperElastic") + r_potential + r_law_type + "Law";
            const auto p_law = CreateLaw(name);

            // Features
            ConstitutiveLaw::Features features;
            p_law->GetLawFeatures(features);
            KRATOS_EXPECT_TRUE(features.mOptions.Is(ConstitutiveLaw::FINITE_STRAINS));
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::THREE_DIMENSIONAL_LAW), r_law_type == "3D");
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::PLANE_STRAIN_LAW), r_law_type == "PlaneStrain2D");
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::PLANE_STRESS_LAW), r_law_type == "PlaneStress2D");
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::AXISYMMETRIC_LAW), r_law_type == "Axisymmetric2D");
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::ANISOTROPIC), r_potential == "HGO");
            KRATOS_EXPECT_EQ(features.mOptions.Is(ConstitutiveLaw::ISOTROPIC), r_potential != "HGO");
            KRATOS_EXPECT_EQ(features.mStrainSize, p_law->GetStrainSize());
            KRATOS_EXPECT_EQ(features.mSpaceDimension, p_law->WorkingSpaceDimension());
            KRATOS_EXPECT_EQ(features.mStrainMeasures.size(), 2);

            // The clone and the factory preserve the type
            const auto p_clone = p_law->Clone();
            KRATOS_EXPECT_TRUE(typeid(*p_clone) == typeid(*p_law));
            Kratos::Parameters factory_parameters(R"({"name" : "HyperElasticFactory"})");
            factory_parameters.AddString("potential", r_potential);
            if (r_law_type != "3D") factory_parameters.AddString("law_type", r_law_type);
            if (is_thermal) factory_parameters.AddBool("thermal", true);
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

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticStressIsTheGradientOfTheStrainEnergy, KratosConstitutiveLawsFastSuite)
{
    const auto properties = AllProperties();
    for (const auto& r_potential : AllPotentials()) {
        for (const auto& r_law_type : LawTypes) {
            RandomDeformation random;
            const auto p_law = CreateLaw("GenericHyperElastic" + r_potential.Name + r_law_type + "Law");
            for (std::size_t sample = 0; sample < 10; ++sample) {
                const Matrix f = random.DeformationGradient(*p_law);
                ExpectNear(CalculateResponse(*p_law, properties, f).Stress, NumericalStress(*p_law, properties, f), 1.0e-8, r_potential.ShearModulus);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticTangentIsTheGradientOfTheStress, KratosConstitutiveLawsFastSuite)
{
    const auto properties = AllProperties();
    for (const auto& r_potential : AllPotentials()) {
        for (const auto& r_law_type : LawTypes) {
            RandomDeformation random;
            const auto p_law = CreateLaw("GenericHyperElastic" + r_potential.Name + r_law_type + "Law");
            for (std::size_t sample = 0; sample < 10; ++sample) {
                const Matrix f = random.DeformationGradient(*p_law);
                auto response = CalculateResponse(*p_law, properties, f);
                const Matrix tangent = response.Tangent;
                ExpectNear(tangent, NumericalTangent(*p_law, properties, response.Strain), 1.0e-8, r_potential.ShearModulus);

                // Major symmetry, the minor ones are implicit in the Voigt notation
                const Matrix transposed_tangent = trans(tangent);
                KRATOS_EXPECT_MATRIX_NEAR(tangent, transposed_tangent, 1.0e-13 * norm_frobenius(tangent));

                // Perturbation utility of the application
                CallLaw(*p_law, properties, f, true, response, [&](ConstitutiveLaw::Parameters& rValues) {
                    p_law->CalculateMaterialResponsePK2(rValues);
                    TangentOperatorCalculatorUtility::CalculateTangentTensor(rValues, p_law.get(), ConstitutiveLaw::StressMeasure_PK2);
                });
                ExpectNear(tangent, response.Tangent, 1.0e-5, r_potential.ShearModulus);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticSpatialTangent, KratosConstitutiveLawsFastSuite)
{
    // The spatial constitutive matrices must be the push-forward of the material one, computed here with the core utility
    const auto properties = AllProperties();
    RandomDeformation random;
    for (const auto& r_potential : AllPotentials()) {
        for (const auto& r_law_type : LawTypes) {
            const auto p_law = CreateLaw("GenericHyperElastic" + r_potential.Name + r_law_type + "Law");
            const Matrix f = random.DeformationGradient(*p_law);
            Matrix reference = CalculateResponse(*p_law, properties, f).Tangent;
            p_law->PushForwardConstitutiveMatrix(reference, f);
            ExpectNear(CalculateResponse(*p_law, properties, f, ConstitutiveLaw::StressMeasure_Kirchhoff).Tangent, reference, 1.0e-12, r_potential.BulkModulus);
            ExpectNear(CalculateValue(*p_law, properties, f, CONSTITUTIVE_MATRIX_KIRCHHOFF), reference, 1.0e-12, r_potential.BulkModulus);
            reference /= MathUtils<double>::Det(f);
            ExpectNear(CalculateResponse(*p_law, properties, f, ConstitutiveLaw::StressMeasure_Cauchy).Tangent, reference, 1.0e-12, r_potential.BulkModulus);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticUndeformedConfiguration, KratosConstitutiveLawsFastSuite)
{
    const auto properties = AllProperties();
    for (const auto& r_potential : AllPotentials()) {
        const auto p_law = CreateLaw("GenericHyperElastic" + r_potential.Name + "3DLaw");
        const auto response = CalculateResponse(*p_law, properties, IdentityMatrix(3));
        KRATOS_EXPECT_NEAR(norm_2(response.Stress), 0.0, 1.0e-13 * r_potential.ShearModulus);
        KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, IdentityMatrix(3), STRAIN_ENERGY), 0.0, 1.0e-13 * r_potential.ShearModulus);

        // Hooke's law
        const double lame_lambda = r_potential.BulkModulus - 2.0 * r_potential.ShearModulus / 3.0;
        Matrix elastic_matrix = ZeroMatrix(6, 6);
        for (std::size_t i = 0; i < 6; ++i) {
            elastic_matrix(i, i) = i < 3 ? 2.0 * r_potential.ShearModulus : r_potential.ShearModulus;
            for (std::size_t j = 0; j < 3 && i < 3; ++j) elastic_matrix(i, j) += lame_lambda;
        }
        ExpectNear(response.Tangent, elastic_matrix, 1.0e-13, r_potential.ShearModulus);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticObjectivity, KratosConstitutiveLawsFastSuite)
{
    const auto properties = AllProperties();
    RandomDeformation random;
    for (const auto& r_potential : AllPotentials()) {
        const auto p_law = CreateLaw("GenericHyperElastic" + r_potential.Name + "3DLaw");
        for (std::size_t sample = 0; sample < 10; ++sample) {
            const Matrix f = random.DeformationGradient(3);
            const Matrix q = random.Rotation();
            const Matrix q_f = prod(q, f);
            const auto reference = CalculateResponse(*p_law, properties, f);
            const auto rotated = CalculateResponse(*p_law, properties, q_f);
            ExpectNear(rotated.Stress, reference.Stress, 1.0e-12, r_potential.BulkModulus);
            ExpectNear(rotated.Tangent, reference.Tangent, 1.0e-12, r_potential.BulkModulus);

            const Matrix cauchy = MathUtils<double>::StressVectorToTensor(CalculateValue(*p_law, properties, f, CAUCHY_STRESS_VECTOR));
            const Matrix rotated_cauchy = prod(q, Matrix(prod(cauchy, trans(q))));
            ExpectNear(MathUtils<double>::StressVectorToTensor(CalculateValue(*p_law, properties, q_f, CAUCHY_STRESS_VECTOR)), rotated_cauchy, 1.0e-12, r_potential.BulkModulus);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticMooneyRivlinIncompressibleLimit, KratosConstitutiveLawsFastSuite)
{
    // Analytical solutions of the incompressible Mooney-Rivlin material, recovered with a large bulk modulus
    const double c10 = 0.3;
    const double c01 = 0.1;
    Properties properties;
    properties.SetValue(C10, c10);
    properties.SetValue(C01, c01);
    properties.SetValue(BULK_MODULUS, 1.0e4);
    const auto p_law = CreateLaw("GenericHyperElasticMooneyRivlin3DLaw");
    constexpr double tolerance = 1.0e-3;

    // Diagonal deformation gradient with the free stretch such that the stress in the direction 3 is zero
    const auto nominal_stress = [&](const std::function<Matrix(double)>& rDeformation, double FreeStretch) {
        const auto free_stress = [&](const double Stretch) {return CalculateValue(*p_law, properties, rDeformation(Stretch), PK2_STRESS_VECTOR)[2];};
        for (std::size_t iteration = 0; iteration < 20; ++iteration) {
            const double derivative = (free_stress(FreeStretch + 1.0e-6) - free_stress(FreeStretch - 1.0e-6)) / 2.0e-6;
            FreeStretch -= free_stress(FreeStretch) / derivative;
        }
        KRATOS_EXPECT_NEAR(free_stress(FreeStretch), 0.0, 1.0e-10);
        const Matrix f = rDeformation(FreeStretch);
        return f(0, 0) * CalculateValue(*p_law, properties, f, PK2_STRESS_VECTOR)[0];
    };
    const auto diagonal = [](const double L1, const double L2, const double L3) {
        Matrix f = ZeroMatrix(3, 3);
        f(0, 0) = L1;
        f(1, 1) = L2;
        f(2, 2) = L3;
        return f;
    };

    for (const double stretch : {0.6, 0.9, 1.1, 1.5, 2.0}) {
        const double uniaxial = nominal_stress([&](const double L) {return diagonal(stretch, L, L);}, 1.0 / std::sqrt(stretch));
        const double uniaxial_reference = 2.0 * (stretch - std::pow(stretch, -2)) * (c10 + c01 / stretch);
        KRATOS_EXPECT_RELATIVE_NEAR(uniaxial, uniaxial_reference, tolerance);

        const double equibiaxial = nominal_stress([&](const double L) {return diagonal(stretch, stretch, L);}, 1.0 / (stretch * stretch));
        const double equibiaxial_reference = 2.0 * (stretch - std::pow(stretch, -5)) * (c10 + c01 * stretch * stretch);
        KRATOS_EXPECT_RELATIVE_NEAR(equibiaxial, equibiaxial_reference, tolerance);
    }

    for (const double gamma : {0.1, 0.5, 1.0}) {
        Matrix f = IdentityMatrix(3);
        f(0, 1) = gamma;
        KRATOS_EXPECT_RELATIVE_NEAR(CalculateValue(*p_law, properties, f, CAUCHY_STRESS_VECTOR)[3], 2.0 * (c10 + c01) * gamma, tolerance);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticNeoHookeanDecoupledMatchesSimoTaylorLaw, KratosConstitutiveLawsFastSuite)
{
    // Same strain energy with C10 = mu / 2 and K = lambda + 2 mu / 3
    Properties properties;
    properties.SetValue(C10, 0.5 * ReferenceModulus);
    properties.SetValue(BULK_MODULUS, 210.0 / (3.0 * (1.0 - 2.0 * 0.3)));
    CompareWithExistingLaw("GenericHyperElasticNeoHookeanDecoupled3DLaw", "HyperElasticSimoTaylorNeoHookean3DLaw", properties);
    CompareWithExistingLaw("GenericHyperElasticNeoHookeanDecoupledPlaneStrain2DLaw", "HyperElasticSimoTaylorNeoHookeanPlaneStrain2DLaw", properties);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticGentLockingLimit, KratosConstitutiveLawsFastSuite)
{
    Properties properties;
    properties.SetValue(SHEAR_MODULUS, 1.0);
    properties.SetValue(GENT_JM, 1.0);
    properties.SetValue(BULK_MODULUS, 10.0);
    const auto p_law = CreateLaw("GenericHyperElasticGent3DLaw");

    // Isochoric uniaxial stretch, I1 - 3 = stretch^2 + 2 / stretch - 3 is 0.5833 for 1.5 and 2.0 for 2.0
    const auto uniaxial = [](const double Stretch) {
        Matrix f = IdentityMatrix(3);
        f(0, 0) = Stretch;
        f(1, 1) = f(2, 2) = 1.0 / std::sqrt(Stretch);
        return f;
    };
    KRATOS_EXPECT_GT(CalculateValue(*p_law, properties, uniaxial(1.5), STRAIN_ENERGY), 0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(CalculateValue(*p_law, properties, uniaxial(2.0), STRAIN_ENERGY), "beyond the locking limit of the Gent potential");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(CalculateResponse(*p_law, properties, uniaxial(2.0)), "beyond the locking limit of the Gent potential");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticPlaneStressState, KratosConstitutiveLawsFastSuite)
{
    // The consistency with the strain energy is checked in the tests for all the laws
    auto properties = AllProperties();
    for (const double bulk_modulus : {400.0, 1.0e5}) { // The second one is almost incompressible
        properties.SetValue(BULK_MODULUS, bulk_modulus);

#define KRATOS_CHECK_PLANE_STRESS(TPotentialName, TBaseLaw) {                                                                    \
            RandomDeformation random;                                                                                            \
            const double shear_modulus = TPotentialName##Potential::InitialShearModulus(TPotentialName##Potential::GetParameters(properties)); \
            const auto p_law = CreateLaw("GenericHyperElastic" #TPotentialName "PlaneStress2DLaw");                              \
            const auto p_3d_law = CreateLaw("GenericHyperElastic" #TPotentialName "3DLaw");                                      \
            for (std::size_t sample = 0; sample < 20; ++sample) {                                                                \
                const Matrix f = random.DeformationGradient(2, 0.25);                                                            \
                const auto [thickness_stretch, normal_stress] = PlaneStressState<TBaseLaw<TPotentialName##Potential>>().Calculate(properties, f); \
                KRATOS_EXPECT_NEAR(normal_stress, 0.0, 1.0e-10 * shear_modulus);                                                 \
                CheckPlaneStressResponse(*p_law, *p_3d_law, properties, f, thickness_stretch, shear_modulus);                    \
            }                                                                                                                    \
        }
        KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_CHECK_PLANE_STRESS)
#undef KRATOS_CHECK_PLANE_STRESS
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticPlaneStressLargeStretches, KratosConstitutiveLawsFastSuite)
{
    // Equibiaxial tension of the incompressible Mooney-Rivlin material, where the thickness is reduced up to 36 times
    auto properties = AllProperties();
    properties.SetValue(BULK_MODULUS, 1.0e8);
    const auto p_neo_hookean_law = CreateLaw("GenericHyperElasticNeoHookeanDecoupledPlaneStress2DLaw");
    const auto p_mooney_rivlin_law = CreateLaw("GenericHyperElasticMooneyRivlinPlaneStress2DLaw");
    for (std::size_t i = 1; i <= 100; ++i) {
        const double stretch = 1.0 + 0.05 * i;
        const Matrix f = stretch * IdentityMatrix(2);
        const double factor = 2.0 * (1.0 - std::pow(stretch, -6));
        const double neo_hookean_stress = factor * properties[C10];
        const double mooney_rivlin_stress = factor * (properties[C10] + properties[C01] * stretch * stretch);
        KRATOS_EXPECT_NEAR(CalculateResponse(*p_neo_hookean_law, properties, f).Stress[0], neo_hookean_stress, 1.0e-3 * neo_hookean_stress);
        KRATOS_EXPECT_NEAR(CalculateResponse(*p_mooney_rivlin_law, properties, f).Stress[0], mooney_rivlin_stress, 1.0e-3 * mooney_rivlin_stress);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticAxisymmetricMatches3D, KratosConstitutiveLawsFastSuite)
{
    // Also with fibres that are not in the plane
    auto properties = AllProperties();
    properties.SetValue(FIBER_DIRECTION_1, Direction(0.2, std::cos(0.7), std::sin(0.7)));
    properties.SetValue(FIBER_DIRECTION_2, Direction(0.2, std::cos(0.7), -std::sin(0.7)));
    RandomDeformation random;
    for (const auto& r_potential : AllPotentials()) {
        const auto p_law = CreateLaw("GenericHyperElastic" + r_potential.Name + "Axisymmetric2DLaw");
        const auto p_3d_law = CreateLaw("GenericHyperElastic" + r_potential.Name + "3DLaw");
        for (std::size_t sample = 0; sample < 10; ++sample) {
            const Matrix f = random.DeformationGradient(*p_law);
            for (const auto measure : StressMeasures) {
                const auto response = CalculateResponse(*p_law, properties, f, measure);
                const auto reference = CalculateResponse(*p_3d_law, properties, f, measure);
                for (std::size_t i = 0; i < 4; ++i) {
                    KRATOS_EXPECT_NEAR(response.Strain[i], reference.Strain[i], 1.0e-15);
                    KRATOS_EXPECT_NEAR(response.Stress[i], reference.Stress[i], 1.0e-12 * r_potential.BulkModulus);
                    for (std::size_t j = 0; j < 4; ++j) {
                        KRATOS_EXPECT_NEAR(response.Tangent(i, j), reference.Tangent(i, j), 1.0e-12 * r_potential.BulkModulus);
                    }
                }
            }
            KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), CalculateValue(*p_3d_law, properties, f, STRAIN_ENERGY), 1.0e-12 * r_potential.BulkModulus);
        }
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(CalculateResponse(*p_law, properties, IdentityMatrix(2)), "The axisymmetric law requires a 3x3 deformation gradient");
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticHGOFibres, KratosConstitutiveLawsFastSuite)
{
    // The two families have the same direction, which is not unitary
    auto properties = AllProperties();
    properties.SetValue(FIBER_DIRECTION_1, Direction(2.0, 0.0, 0.0));
    properties.SetValue(FIBER_DIRECTION_2, Direction(-3.0, 0.0, 0.0));
    const double k1 = properties[HGO_K1];
    const double k2 = properties[HGO_K2];
    const auto p_law = CreateLaw("GenericHyperElasticHGO3DLaw");
    const auto p_matrix_law = CreateLaw("GenericHyperElasticNeoHookeanDecoupled3DLaw"); // Without fibres

    // At both sides of I4 = 1 and exactly there
    for (const double stretch : {0.7, 0.99, 1.0 - 1.0e-6, 1.0, 1.0 + 1.0e-6, 1.01, 1.4}) {
        Matrix f = IdentityMatrix(3);
        f(0, 0) = stretch;
        f(0, 1) = 0.2;
        f(1, 2) = -0.1;
        f(2, 2) = 1.1;
        const double fibre_strain = stretch * stretch - 1.0; // I4 - 1
        const bool is_active = fibre_strain > 0.0;
        const double exponential = std::exp(k2 * fibre_strain * fibre_strain);

        auto reference = CalculateResponse(*p_matrix_law, properties, f);
        double energy = CalculateValue(*p_matrix_law, properties, f, STRAIN_ENERGY);
        if (is_active) {
            energy += k1 / k2 * (exponential - 1.0);
            reference.Stress[0] += 4.0 * k1 * fibre_strain * exponential;
            reference.Tangent(0, 0) += 8.0 * k1 * exponential * (1.0 + 2.0 * k2 * fibre_strain * fibre_strain);
        }

        const auto response = CalculateResponse(*p_law, properties, f);
        ExpectNear(response.Stress, reference.Stress, 1.0e-12, 400.0);
        ExpectNear(response.Tangent, reference.Tangent, 1.0e-12, 400.0);
        KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), energy, 1.0e-12 * 400.0);

        // The numerical derivatives are only valid if the perturbation does not cross the switch
        if (std::abs(fibre_strain) > 1.0e-2) {
            ExpectNear(response.Stress, NumericalStress(*p_law, properties, f), 1.0e-8, 60.0);
            ExpectNear(response.Tangent, NumericalTangent(*p_law, properties, response.Strain), 1.0e-8, 60.0);
        }
    }

    // Check
    const Geometry<Node> geometry;
    const ProcessInfo process_info;
    KRATOS_EXPECT_EQ(p_law->Check(properties, geometry, process_info), 0);
    const auto p_plane_stress_law = CreateLaw("GenericHyperElasticHGOPlaneStress2DLaw");
    KRATOS_EXPECT_EQ(p_plane_stress_law->Check(properties, geometry, process_info), 0);
    properties.SetValue(FIBER_DIRECTION_1, Direction(1.0, 0.0, 1.0));
    KRATOS_EXPECT_EQ(p_law->Check(properties, geometry, process_info), 0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_plane_stress_law->Check(properties, geometry, process_info), "FIBER_DIRECTION_1 must be in the plane or normal to it in plane stress");
    properties.SetValue(FIBER_DIRECTION_1, Direction(0.0, 0.0, 0.0));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(properties, geometry, process_info), "FIBER_DIRECTION_1 is null");
    properties.Erase(FIBER_DIRECTION_1);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(properties, geometry, process_info), "FIBER_DIRECTION_1 is not defined for the HGO potential");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticOgdenMatchesNeoHookeanDecoupled, KratosConstitutiveLawsFastSuite)
{
    // One term with alpha = 2 is the decoupled Neo-Hookean potential with C10 = mu / 2
    // Two terms with alpha = 2 and alpha = -2 are the Mooney-Rivlin one, as the I2 bar is the sum of the inverse squares
    auto properties = AllProperties();
    properties.SetValue(OGDEN_MU, ScalarVector(1, 2.0 * properties[C10]));
    properties.SetValue(OGDEN_ALPHA, ScalarVector(1, 2.0));
    auto two_terms_properties = AllProperties();
    Vector ogden_mu(2), ogden_alpha(2);
    ogden_mu[0] = 2.0 * properties[C10];
    ogden_mu[1] = 2.0 * properties[C01];
    ogden_alpha[0] = 2.0;
    ogden_alpha[1] = -2.0;
    two_terms_properties.SetValue(OGDEN_MU, ogden_mu);
    two_terms_properties.SetValue(OGDEN_ALPHA, ogden_alpha);

    for (const auto& r_law_type : LawTypes) {
        const auto p_ogden = CreateLaw("GenericHyperElasticOgden" + r_law_type + "Law");
        const auto p_neo_hookean = CreateLaw("GenericHyperElasticNeoHookeanDecoupled" + r_law_type + "Law");
        const auto p_mooney_rivlin = CreateLaw("GenericHyperElasticMooneyRivlin" + r_law_type + "Law");
        RandomDeformation random;
        for (std::size_t sample = 0; sample < 50; ++sample) {
            const Matrix f = random.DeformationGradient(*p_ogden);
            for (const auto measure : StressMeasures) {
                const auto one_term = CalculateResponse(*p_ogden, properties, f, measure);
                const auto neo_hookean = CalculateResponse(*p_neo_hookean, properties, f, measure);
                ExpectNear(one_term.Stress, neo_hookean.Stress, 1.0e-11, 400.0);
                ExpectNear(one_term.Tangent, neo_hookean.Tangent, 1.0e-11, 400.0);
                const auto two_terms = CalculateResponse(*p_ogden, two_terms_properties, f, measure);
                const auto mooney_rivlin = CalculateResponse(*p_mooney_rivlin, properties, f, measure);
                ExpectNear(two_terms.Stress, mooney_rivlin.Stress, 1.0e-11, 400.0);
                ExpectNear(two_terms.Tangent, mooney_rivlin.Tangent, 1.0e-11, 400.0);
            }
            KRATOS_EXPECT_NEAR(CalculateValue(*p_ogden, properties, f, STRAIN_ENERGY), CalculateValue(*p_neo_hookean, properties, f, STRAIN_ENERGY), 1.0e-10);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericHyperElasticOgdenRepeatedStretches, KratosConstitutiveLawsFastSuite)
{
    const auto properties = AllProperties();
    const auto p_law = CreateLaw("GenericHyperElasticOgden3DLaw");
    RandomDeformation random;

    // F = Q1 diag(stretches) Q2^T. Two and three equal stretches, the undeformed configuration and stretches with
    // differences around the tolerance used to replace the quotient by its limit
    std::vector<array_1d<double, 3>> stretches{
        Direction(1.0, 1.0, 1.0), Direction(1.2, 1.2, 1.2), Direction(1.3, 1.3, 0.8), Direction(0.8, 1.3, 1.3), Direction(1.3, 0.8, 1.3)};
    for (const double difference : {1.0e-14, 1.0e-10, 1.0e-7, 0.9e-5, 1.1e-5, 1.0e-4, 1.0e-2}) {
        stretches.push_back(Direction(1.3, 1.3 + difference, 0.8));
        stretches.push_back(Direction(1.0, 1.0 + difference, 1.0 - difference));
    }

    for (const auto& r_stretches : stretches) {
        for (const bool is_rotated : {false, true}) {
            Matrix f = ZeroMatrix(3, 3);
            for (std::size_t i = 0; i < 3; ++i) f(i, i) = r_stretches[i];
            if (is_rotated) {
                f = prod(random.Rotation(), f);
                f = prod(f, random.Rotation());
            }
            const auto response = CalculateResponse(*p_law, properties, f);
            ExpectNear(response.Stress, NumericalStress(*p_law, properties, f), 1.0e-8, 70.0);
            ExpectNear(response.Tangent, NumericalTangent(*p_law, properties, response.Strain), 1.0e-8, 70.0);
        }
    }

    // Check
    const Geometry<Node> geometry;
    const ProcessInfo process_info;
    KRATOS_EXPECT_EQ(p_law->Check(properties, geometry, process_info), 0);
    auto wrong_properties = AllProperties();
    wrong_properties.SetValue(OGDEN_ALPHA, ScalarVector(2, 1.0));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(wrong_properties, geometry, process_info), "OGDEN_ALPHA must have the same size as OGDEN_MU");
    wrong_properties.SetValue(OGDEN_ALPHA, ZeroVector(3));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(wrong_properties, geometry, process_info), "The components of OGDEN_ALPHA cannot be zero");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(HyperElasticLawsWithProvidedStrain, KratosConstitutiveLawsFastSuite)
{
    // The existing laws must not modify the strain provided by the element
    const auto properties = YoungPoissonProperties();
    RandomDeformation random;
    for (const std::string name : {"HyperElastic3DLaw", "HyperElasticPlaneStrain2DLaw", "KirchhoffSaintVenant3DLaw", "KirchhoffSaintVenantPlaneStrain2DLaw",
        "KirchhoffSaintVenantPlaneStress2DLaw", "HyperElasticSimoTaylorNeoHookean3DLaw", "HyperElasticSimoTaylorNeoHookeanPlaneStrain2DLaw"}) {
        const auto p_law = CreateLaw(name);
        const Matrix f = random.DeformationGradient(p_law->WorkingSpaceDimension());
        const Matrix green_lagrange_tensor = 0.5 * (prod(trans(f), f) - IdentityMatrix(f.size1()));
        const Vector green_lagrange = MathUtils<double>::StrainTensorToVector(green_lagrange_tensor, p_law->GetStrainSize());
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

/***********************************************************************************/
/***********************************************************************************/

namespace
{

constexpr double ReferenceTemperature = 20.0;
constexpr double ExpansionCoefficient = 2.0e-4;

Properties ThermalProperties()
{
    auto properties = AllProperties();
    properties.SetValue(THERMAL_EXPANSION_COEFFICIENT, ExpansionCoefficient);
    properties.SetValue(REFERENCE_TEMPERATURE, ReferenceTemperature);
    return properties;
}

/// The property changes linearly with the temperature, from its value at 0 to the one multiplied by the factor at 1000
void SetTemperatureTable(Properties& rProperties, const Variable<double>& rVariable, const double Factor)
{
    Table<double> table;
    table.insert(0.0, rProperties[rVariable]);
    table.insert(1000.0, Factor * rProperties[rVariable]);
    rProperties.SetTable(TEMPERATURE, rVariable, table);
    const TableAccessor accessor(TEMPERATURE, "node_historical");
    rProperties.SetAccessor(rVariable, accessor.Clone());
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(GenericThermalHyperElasticReferenceTemperature, KratosConstitutiveLawsFastSuite)
{
    // Without a change of temperature the laws are the ones without temperature
    const auto properties = ThermalProperties();
    const ThermalState state(ReferenceTemperature);
    RandomDeformation random;
    for (const auto& r_potential : AllPotentials()) {
        for (const auto& r_law_type : LawTypes) {
            const auto p_law = state.CreateLaw("GenericThermalHyperElastic" + r_potential.Name + r_law_type + "Law", properties);
            const auto p_reference_law = CreateLaw("GenericHyperElastic" + r_potential.Name + r_law_type + "Law");
            for (std::size_t sample = 0; sample < 5; ++sample) {
                const Matrix f = random.DeformationGradient(*p_law);
                for (const auto measure : StressMeasures) {
                    const auto response = CalculateResponse(*p_law, properties, f, measure);
                    const auto reference = CalculateResponse(*p_reference_law, properties, f, measure);
                    ExpectNear(response.Strain, reference.Strain, 1.0e-12, 1.0);
                    ExpectNear(response.Stress, reference.Stress, 1.0e-11, r_potential.BulkModulus);
                    ExpectNear(response.Tangent, reference.Tangent, 1.0e-11, r_potential.BulkModulus);
                }
                KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), CalculateValue(*p_reference_law, properties, f, STRAIN_ENERGY), 1.0e-11 * r_potential.BulkModulus);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericThermalHyperElasticFreeExpansion, KratosConstitutiveLawsFastSuite)
{
    const auto properties = ThermalProperties();
    for (const double temperature : {-480.0, 25.0, 520.0}) {
        const double thermal_stretch = std::exp(ExpansionCoefficient * (temperature - ReferenceTemperature));
        const ThermalState state(temperature);
        for (const auto& r_potential : AllPotentials()) {
            for (const std::string law_type : {"3D", "PlaneStress2D", "Axisymmetric2D"}) {
                const auto p_law = state.CreateLaw("GenericThermalHyperElastic" + r_potential.Name + law_type + "Law", properties);
                const Matrix identity = IdentityMatrix(law_type == "PlaneStress2D" ? 2 : 3);
                const Matrix f = thermal_stretch * identity;
                const auto response = CalculateResponse(*p_law, properties, f);
                KRATOS_EXPECT_NEAR(norm_inf(response.Stress), 0.0, 1.0e-12 * r_potential.BulkModulus);
                KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), 0.0, 1.0e-12 * r_potential.BulkModulus);

                // The strain is the total one
                KRATOS_EXPECT_NEAR(response.Strain[0], 0.5 * (thermal_stretch * thermal_stretch - 1.0), 1.0e-14);

                // The elastic part of the deformation is null. The fibres only work in tension, so the tangent of HGO is not continuous there
                if (r_potential.Name == "HGO") continue;
                const auto p_reference_law = CreateLaw("GenericHyperElastic" + r_potential.Name + law_type + "Law");
                const Matrix reference = CalculateResponse(*p_reference_law, properties, identity).Tangent / thermal_stretch;
                ExpectNear(response.Tangent, reference, 1.0e-11, r_potential.BulkModulus);
            }

            // In plane strain the expansion is prevented in the normal direction
            const auto p_law = state.CreateLaw("GenericThermalHyperElastic" + r_potential.Name + "PlaneStrain2DLaw", properties);
            const auto p_3d_law = state.CreateLaw("GenericThermalHyperElastic" + r_potential.Name + "3DLaw", properties);
            Matrix f = thermal_stretch * IdentityMatrix(3);
            f(2, 2) = 1.0;
            const Matrix in_plane_f = thermal_stretch * IdentityMatrix(2);
            const Vector stress = CalculateResponse(*p_law, properties, in_plane_f).Stress;
            const Vector reference = CalculateResponse(*p_3d_law, properties, f).Stress;
            KRATOS_EXPECT_GT(std::abs(reference[0]), 1.0e-5 * r_potential.BulkModulus);
            KRATOS_EXPECT_NEAR(stress[0], reference[0], 1.0e-12 * r_potential.BulkModulus);
            KRATOS_EXPECT_NEAR(stress[1], reference[1], 1.0e-12 * r_potential.BulkModulus);
            KRATOS_EXPECT_NEAR(stress[2], reference[3], 1.0e-12 * r_potential.BulkModulus);
        }

        // The thickness of the plane stress laws
#define KRATOS_CHECK_THICKNESS(TPotentialName, TBaseLaw) {                                                                        \
            PlaneStressState<GenericThermalHyperElasticLaw3D<TBaseLaw<TPotentialName##Potential>>> law;                           \
            law.InitializeMaterial(properties, Geometry<Node>(), Vector());                                                       \
            const Matrix f = thermal_stretch * IdentityMatrix(2);                                                                 \
            const double thickness_stretch = law.Calculate(properties, f).first;                                                  \
            KRATOS_EXPECT_NEAR(thickness_stretch, thermal_stretch, 1.0e-12);                                                      \
        }
        KRATOS_FOR_EACH_GENERIC_HYPERELASTIC_POTENTIAL(KRATOS_CHECK_THICKNESS)
#undef KRATOS_CHECK_THICKNESS
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericThermalHyperElasticConsistency, KratosConstitutiveLawsFastSuite)
{
    // The stress and the tangent are the derivatives of the strain energy and the stress at constant temperature
    auto properties = ThermalProperties();
    for (const auto* p_variable : {&YOUNG_MODULUS, &C10, &SHEAR_MODULUS, &BULK_MODULUS}) {
        SetTemperatureTable(properties, *p_variable, 0.5);
    }
    const ThermalState state(520.0);
    for (const auto& r_potential : AllPotentials()) {
        for (const auto& r_law_type : LawTypes) {
            RandomDeformation random;
            const auto p_law = state.CreateLaw("GenericThermalHyperElastic" + r_potential.Name + r_law_type + "Law", properties);
            for (std::size_t sample = 0; sample < 5; ++sample) {
                const Matrix f = random.DeformationGradient(*p_law);
                const auto response = CalculateResponse(*p_law, properties, f);
                ExpectNear(response.Stress, NumericalStress(*p_law, properties, f), 1.0e-8, r_potential.ShearModulus);
                ExpectNear(response.Tangent, NumericalTangent(*p_law, properties, response.Strain), 1.0e-8, r_potential.ShearModulus);

                Matrix spatial_tangent = response.Tangent;
                p_law->PushForwardConstitutiveMatrix(spatial_tangent, f);
                ExpectNear(CalculateResponse(*p_law, properties, f, ConstitutiveLaw::StressMeasure_Kirchhoff).Tangent, spatial_tangent, 1.0e-12, r_potential.BulkModulus);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericThermalHyperElasticSaintVenantKirchhoffClosedForm, KratosConstitutiveLawsFastSuite)
{
    // Equation 2.21 of Lubarda (2004)
    const auto properties = ThermalProperties();
    const double mu = 210.0 / 2.6;
    const double lambda = 210.0 * 0.3 / (1.3 * 0.4);
    const double bulk_modulus = lambda + 2.0 * mu / 3.0;
    RandomDeformation random;
    for (const double temperature : {-480.0, 520.0}) {
        const ThermalState state(temperature);
        const auto p_law = state.CreateLaw("GenericThermalHyperElasticSaintVenantKirchhoff3DLaw", properties);
        const double stretch = std::exp(ExpansionCoefficient * (temperature - ReferenceTemperature));
        for (std::size_t sample = 0; sample < 20; ++sample) {
            const Matrix f = random.DeformationGradient(3);
            const Matrix strain = 0.5 * (prod(trans(f), f) - IdentityMatrix(3));
            const double trace = strain(0, 0) + strain(1, 1) + strain(2, 2);
            const Matrix stress = (lambda * trace * IdentityMatrix(3) + 2.0 * mu * strain) / stretch - 1.5 * (stretch - 1.0 / stretch) * bulk_modulus * IdentityMatrix(3);
            ExpectNear(CalculateResponse(*p_law, properties, f).Stress, MathUtils<double>::StressTensorToVector(stress, 6), 1.0e-12, ReferenceModulus);
        }
    }

    // With small strains all the potentials that depend on the same moduli are the linear thermoelastic law
    const ThermalState state(ReferenceTemperature + 0.01);
    const auto p_linear_law = state.CreateLaw("ThermalElasticIsotropic3D", properties);
    Vector strain(6);
    for (std::size_t i = 0; i < 6; ++i) {
        strain[i] = random.Number(-1.0e-6, 1.0e-6);
    }
    const Vector reference = CalculateResponseFromStrain(*p_linear_law, properties, strain).Stress;
    for (const std::string potential : {"SaintVenantKirchhoff", "NeoHookean"}) {
        const auto p_law = state.CreateLaw("GenericThermalHyperElastic" + potential + "3DLaw", properties);
        ExpectNear(CalculateResponseFromStrain(*p_law, properties, strain).Stress, reference, 2.0e-5, 0.0);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericThermalHyperElasticTemperatureDependentMaterial, KratosConstitutiveLawsFastSuite)
{
    // Moduli: S(F) = t S0(F / t), where S0 is the stress without temperature calculated with the moduli at the current temperature
    ThermalState state(520.0);
    const double stretch = std::exp(ExpansionCoefficient * 500.0);
    const std::vector<const Variable<double>*> variables{&YOUNG_MODULUS, &C10, &C01, &C20, &C30, &SHEAR_MODULUS, &GENT_JM, &ARRUDA_BOYCE_LOCKING_STRETCH, &HGO_K1, &HGO_K2, &BULK_MODULUS};
    auto properties = ThermalProperties();
    auto current_properties = AllProperties();
    for (const auto* p_variable : variables) {
        SetTemperatureTable(properties, *p_variable, 1.2);
        current_properties.SetValue(*p_variable, 1.104 * current_properties[*p_variable]);
    }
    RandomDeformation random;
    for (const auto& r_potential : AllPotentials()) {
        for (const std::string law_type : {"3D", "PlaneStress2D", "Axisymmetric2D"}) {
            const auto p_law = state.CreateLaw("GenericThermalHyperElastic" + r_potential.Name + law_type + "Law", properties);
            const auto p_reference_law = CreateLaw("GenericHyperElastic" + r_potential.Name + law_type + "Law");
            for (std::size_t sample = 0; sample < 5; ++sample) {
                const Matrix f = random.DeformationGradient(*p_law);
                const Matrix elastic_f = f / stretch;
                const auto response = CalculateResponse(*p_law, properties, f);
                const auto reference = CalculateResponse(*p_reference_law, current_properties, elastic_f);
                ExpectNear(response.Stress, stretch * reference.Stress, 1.0e-10, r_potential.BulkModulus);
                ExpectNear(response.Tangent, Matrix(reference.Tangent / stretch), 1.0e-10, r_potential.BulkModulus);
                const double reference_energy = std::pow(stretch, 3) * CalculateValue(*p_reference_law, current_properties, elastic_f, STRAIN_ENERGY);
                KRATOS_EXPECT_NEAR(CalculateValue(*p_law, properties, f, STRAIN_ENERGY), reference_energy, 1.0e-10 * r_potential.BulkModulus);
            }
        }
    }

    // Expansion coefficient. The stretch is the exponential of the area under the table
    auto expansion_properties = ThermalProperties();
    Table<double> table;
    table.insert(0.0, 1.0e-4);
    table.insert(100.0, 3.0e-4);
    table.insert(200.0, 1.0e-4);
    expansion_properties.SetTable(TEMPERATURE, THERMAL_EXPANSION_COEFFICIENT, table);
    const auto check_expansion = [&](const double Reference, const double Temperature, const double LogarithmicStretch) {
        expansion_properties.SetValue(REFERENCE_TEMPERATURE, Reference);
        state.SetTemperature(Temperature);
        const auto p_law = state.CreateLaw("GenericThermalHyperElasticNeoHookean3DLaw", expansion_properties);
        const Matrix f = std::exp(LogarithmicStretch) * IdentityMatrix(3);
        KRATOS_EXPECT_NEAR(norm_inf(CalculateResponse(*p_law, expansion_properties, f).Stress), 0.0, 1.0e-12 * ReferenceModulus);
    };
    check_expansion(50.0, 150.0, 0.025);    // Through the maximum
    check_expansion(150.0, 50.0, -0.025);   // Cooling
    check_expansion(0.0, 50.0, 0.0075);     // From the first point
    check_expansion(50.0, 50.0, 0.0);
    check_expansion(200.0, 0.0, -0.04);     // The whole table
    check_expansion(50.0, -50.0, -0.01);    // Extrapolation, as the tables do
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(GenericThermalHyperElasticInput, KratosConstitutiveLawsFastSuite)
{
    ThermalState state(520.0);
    auto& r_geometry = state.GetGeometry();
    const ProcessInfo process_info;
    const auto properties = ThermalProperties();
    const auto p_law = state.CreateLaw("GenericThermalHyperElasticYeoh3DLaw", properties);
    KRATOS_EXPECT_EQ(p_law->Check(properties, r_geometry, process_info), 0);

    // The reference temperature is saved and cloned
    RandomDeformation random;
    const Matrix f = random.DeformationGradient(3);
    const Vector stress = CalculateResponse(*p_law, properties, f).Stress;
    KRATOS_EXPECT_GT(norm_2(stress - CalculateResponse(*CreateLaw("GenericThermalHyperElasticYeoh3DLaw"), properties, f).Stress), 0.1);
    StreamSerializer serializer;
    serializer.save("Law", p_law);
    ConstitutiveLaw::Pointer p_loaded;
    serializer.load("Law", p_loaded);
    KRATOS_EXPECT_VECTOR_NEAR(CalculateResponse(*p_loaded, properties, f).Stress, stress, 0.0);
    KRATOS_EXPECT_VECTOR_NEAR(CalculateResponse(*p_law->Clone(), properties, f).Stress, stress, 0.0);

    // Wrong input
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(AllProperties(), r_geometry, process_info), "REFERENCE_TEMPERATURE is not defined");
    auto wrong_properties = AllProperties();
    wrong_properties.SetValue(REFERENCE_TEMPERATURE, 20.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(wrong_properties, r_geometry, process_info), "THERMAL_EXPANSION_COEFFICIENT is not defined");
    auto expansion_properties = ThermalProperties();
    const TableAccessor accessor(TEMPERATURE, "node_historical");
    expansion_properties.SetAccessor(THERMAL_EXPANSION_COEFFICIENT, accessor.Clone());
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(expansion_properties, r_geometry, process_info), "The accessor of THERMAL_EXPANSION_COEFFICIENT requires a table for TEMPERATURE");
    auto ogden_properties = ThermalProperties();
    ogden_properties.SetAccessor(OGDEN_MU, accessor.Clone());
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(ogden_properties, r_geometry, process_info), "OGDEN_MU cannot depend on the temperature");
    const Triangle2D3<Node> geometry_without_temperature(Kratos::make_intrusive<Node>(1, 0.0, 0.0, 0.0), Kratos::make_intrusive<Node>(2, 1.0, 0.0, 0.0), Kratos::make_intrusive<Node>(3, 0.0, 1.0, 0.0));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_law->Check(properties, geometry_without_temperature, process_info), "The TEMPERATURE variable is not available at the nodes");

    // The reference temperature of the geometry has priority
    r_geometry.SetValue(REFERENCE_TEMPERATURE, 520.0);
    const auto p_initial_law = state.CreateLaw("GenericThermalHyperElasticYeoh3DLaw", properties);
    const Vector reference = CalculateResponse(*CreateLaw("GenericHyperElasticYeoh3DLaw"), properties, f).Stress;
    ExpectNear(CalculateResponse(*p_initial_law, properties, f).Stress, reference, 1.0e-11, 400.0);
}

} // namespace Kratos::Testing
