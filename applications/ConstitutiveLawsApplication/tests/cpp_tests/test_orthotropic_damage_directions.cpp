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

// Application includes
#include "constitutive_laws_application_variables.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{
namespace
{

using Tensor = BoundedMatrix<double, 3, 3>;

const std::vector<std::string> OrthotropicCriteria{"VonMises", "Rankine", "Tresca", "DruckerPrager", "MohrCoulomb", "ModifiedMohrCoulomb", "SimoJu"};

/**
* @brief Evaluates a 3D orthotropic damage law, given the stress that it would have without damage
*/
class OrthotropicDamageTester
{
public:
    explicit OrthotropicDamageTester(const std::string& rCriterion)
        : mpLaw(KratosComponents<ConstitutiveLaw>::Get("SmallStrainOrthotropicDamage" + rCriterion + "3D").Clone())
    {
        auto& r_model_part = mModel.CreateModelPart("Main");
        mpGeometry = Kratos::make_shared<Quadrilateral2D4<Node>>(
            r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0), r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0),
            r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0), r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0));
        mProperties.SetValue(YOUNG_MODULUS, YoungModulus);
        mProperties.SetValue(POISSON_RATIO, PoissonRatio);
        mProperties.SetValue(YIELD_STRESS, 1.0);
        mProperties.SetValue(FRACTURE_ENERGY, FractureEnergy);
        mProperties.SetValue(FRICTION_ANGLE, 32.0);
        mProperties.SetValue(DILATANCY_ANGLE, 16.0);
        mProperties.SetValue(COHESION, 1.0);
        mProperties.SetValue(SOFTENING_TYPE, 1);
        mpLaw->InitializeMaterial(mProperties, *mpGeometry, Vector(4, 0.25));
    }

    static Vector ElasticStrain(const Tensor& rStress)
    {
        const double trace = rStress(0, 0) + rStress(1, 1) + rStress(2, 2);
        Vector strain(6);
        for (std::size_t i = 0; i < 3; ++i) {
            strain[i] = ((1.0 + PoissonRatio) * rStress(i, i) - PoissonRatio * trace) / YoungModulus;
        }
        const double factor = 2.0 * (1.0 + PoissonRatio) / YoungModulus;
        strain[3] = factor * rStress(0, 1);
        strain[4] = factor * rStress(1, 2);
        strain[5] = factor * rStress(0, 2);
        return strain;
    }

    Vector Calculate(Vector Strain, const bool Finalize = false, Matrix* pTangent = nullptr)
    {
        Vector stress = ZeroVector(6);
        Matrix constitutive_matrix = ZeroMatrix(6, 6);
        ConstitutiveLaw::Parameters parameters(*mpGeometry, mProperties, mProcessInfo);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, pTangent != nullptr);
        parameters.SetStrainVector(Strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(constitutive_matrix);
        mpLaw->CalculateMaterialResponseCauchy(parameters);
        const Vector result = stress;
        if (pTangent) *pTangent = constitutive_matrix;
        if (Finalize) mpLaw->FinalizeMaterialResponseCauchy(parameters);
        return result;
    }

    /// Returns the normal stresses in the given axes, and checks that there is no shear
    array_1d<double, 3> CalculatePrincipal(const array_1d<double, 3>& rElasticStress, const Tensor& rAxes, const bool Finalize = false)
    {
        Tensor elastic_stress = ZeroMatrix(3, 3);
        for (std::size_t i = 0; i < 3; ++i) elastic_stress(i, i) = rElasticStress[i];
        elastic_stress = prod(Tensor(prod(rAxes, elastic_stress)), trans(rAxes));
        const Vector stress = Calculate(ElasticStrain(elastic_stress), Finalize);
        Tensor stress_tensor;
        stress_tensor(0, 0) = stress[0];
        stress_tensor(1, 1) = stress[1];
        stress_tensor(2, 2) = stress[2];
        stress_tensor(0, 1) = stress_tensor(1, 0) = stress[3];
        stress_tensor(1, 2) = stress_tensor(2, 1) = stress[4];
        stress_tensor(0, 2) = stress_tensor(2, 0) = stress[5];
        const Tensor local_stress = prod(Tensor(prod(trans(rAxes), stress_tensor)), rAxes);
        KRATOS_EXPECT_NEAR(std::abs(local_stress(0, 1)) + std::abs(local_stress(1, 2)) + std::abs(local_stress(0, 2)), 0.0, 1.0e-7);
        return array_1d<double, 3>{local_stress(0, 0), local_stress(1, 1), local_stress(2, 2)};
    }

    static constexpr double YoungModulus = 1000.0;
    static constexpr double PoissonRatio = 0.3;
    static constexpr double FractureEnergy = 0.005;

private:
    Model mModel;
    ConstitutiveLaw::Pointer mpLaw;
    Geometry<Node>::Pointer mpGeometry;
    Properties mProperties;
    ProcessInfo mProcessInfo;
};

// NOTE: The tolerance considers that the principal stresses have an error of about 1.0e-8 when two of them are equal

/// The six orders of the axes, and the same ones rotated
std::vector<Tensor> OrthotropicDamageAxes()
{
    // Rotation of 0.5 and 0.3 radians around Z and X
    Tensor rotation_z = IdentityMatrix(3), rotation_x = IdentityMatrix(3);
    rotation_z(0, 0) = rotation_z(1, 1) = std::cos(0.5);
    rotation_z(1, 0) = std::sin(0.5);
    rotation_z(0, 1) = -rotation_z(1, 0);
    rotation_x(1, 1) = rotation_x(2, 2) = std::cos(0.3);
    rotation_x(2, 1) = std::sin(0.3);
    rotation_x(1, 2) = -rotation_x(2, 1);
    const Tensor rotation = prod(rotation_z, rotation_x);

    std::vector<Tensor> axes;
    std::array<std::size_t, 3> order{0, 1, 2};
    do {
        Tensor permutation = ZeroMatrix(3, 3);
        for (std::size_t i = 0; i < 3; ++i) permutation(order[i], i) = 1.0;
        axes.push_back(permutation);
        axes.push_back(prod(rotation, permutation));
    } while (std::next_permutation(order.begin(), order.end()));
    return axes;
}

/// Stress given the elastic one and the damage of each direction
array_1d<double, 3> OrthotropicDamageStress(const array_1d<double, 3>& rElasticStress, const array_1d<double, 3>& rDamage)
{
    constexpr double nu = OrthotropicDamageTester::PoissonRatio;
    const double trace = rElasticStress[0] + rElasticStress[1] + rElasticStress[2];
    array_1d<double, 3> stress = ZeroVector(3);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const double strain = (1.0 + nu) * rElasticStress[j] - nu * trace;
            stress[i] += std::sqrt((1.0 - rDamage[i]) * (1.0 - rDamage[j])) * (i == j ? 1.0 - nu : nu) * strain / ((1.0 + nu) * (1.0 - 2.0 * nu));
        }
    }
    return stress;
}

}

/**
* Check the orthotropic damage laws in the elastic range, and in compression, for any order of the axes
*/
KRATOS_TEST_CASE_IN_SUITE(OrthotropicDamageElastic, KratosConstitutiveLawsFastSuite)
{
    for (const auto& r_criterion : OrthotropicCriteria) {
        for (const auto& r_axes : OrthotropicDamageAxes()) {
            // The first ones are below the yield stress, and the last ones do not have tension
            for (const auto& r_stress : {array_1d<double, 3>{0.2, 0.1, -0.2}, array_1d<double, 3>{-0.2, 0.0, 0.0}, array_1d<double, 3>{0.2, 0.0, 0.0},
                    array_1d<double, 3>{-4.0, 0.0, 0.0}, array_1d<double, 3>{-4.0, -4.0, 0.0}, array_1d<double, 3>{-4.0, -1.0, -0.5}}) {
                OrthotropicDamageTester law(r_criterion);
                law.CalculatePrincipal(r_stress, r_axes, true);
                KRATOS_EXPECT_VECTOR_NEAR(law.CalculatePrincipal(r_stress, r_axes), r_stress, 1.0e-7);
            }
        }
    }
}

/**
* Check that the damage does not depend on the order of the axes, and that it is only in the directions in tension
*/
KRATOS_TEST_CASE_IN_SUITE(OrthotropicDamageAxesOrder, KratosConstitutiveLawsFastSuite)
{
    const auto axes = OrthotropicDamageAxes();
    for (const auto& r_criterion : OrthotropicCriteria) {
        for (const auto& r_stress : {array_1d<double, 3>{4.0, 2.5, -1.0}, array_1d<double, 3>{4.0, -0.5, -2.0}, array_1d<double, 3>{6.0, 4.0, 2.0}}) {
            const auto reference = OrthotropicDamageTester(r_criterion).CalculatePrincipal(r_stress, axes[0]);
            KRATOS_EXPECT_LT(reference[0], 0.7 * r_stress[0]);
            for (const auto& r_axes : axes) {
                KRATOS_EXPECT_VECTOR_NEAR(OrthotropicDamageTester(r_criterion).CalculatePrincipal(r_stress, r_axes), reference, 1.0e-7);
            }
        }

        // Only the first direction is damaged, which is obtained from its stress
        const array_1d<double, 3> elastic_stress{4.0, -0.5, -2.0};
        const auto stress = OrthotropicDamageTester(r_criterion).CalculatePrincipal(elastic_stress, axes[0]);
        double minimum = 0.0, maximum = 1.0;
        for (std::size_t i = 0; i < 60; ++i) {
            const double damage = 0.5 * (minimum + maximum);
            (OrthotropicDamageStress(elastic_stress, array_1d<double, 3>{damage, 0.0, 0.0})[0] > stress[0] ? minimum : maximum) = damage;
        }
        KRATOS_EXPECT_VECTOR_NEAR(stress, OrthotropicDamageStress(elastic_stress, array_1d<double, 3>{minimum, 0.0, 0.0}), 1.0e-7);

        // The same tension gives the same damage
        const auto biaxial_stress = OrthotropicDamageTester(r_criterion).CalculatePrincipal(array_1d<double, 3>{4.0, 4.0, 0.0}, axes[0]);
        KRATOS_EXPECT_NEAR(biaxial_stress[0], biaxial_stress[1], 1.0e-7);
        KRATOS_EXPECT_LT(biaxial_stress[0], 2.8);
    }
}

/**
* Check the damage of each direction with the Rankine criterion, which is given by its principal stress
*/
KRATOS_TEST_CASE_IN_SUITE(OrthotropicDamageRankine, KratosConstitutiveLawsFastSuite)
{
    // Exponential softening, with the characteristic length of the geometry
    const double length = 0.5 * std::sqrt(2.0);
    const double a = 1.0 / (OrthotropicDamageTester::FractureEnergy * OrthotropicDamageTester::YoungModulus / length - 0.5);
    auto damage = [&](const double Stress) { return Stress > 1.0 ? 1.0 - std::exp(a * (1.0 - Stress)) / Stress : 0.0; };
    for (const auto& r_stress : {array_1d<double, 3>{2.0, 1.5, -1.0}, array_1d<double, 3>{2.0, 2.0, 0.0}, array_1d<double, 3>{3.0, 2.0, 1.2}, array_1d<double, 3>{2.0, 0.5, -4.0}}) {
        const array_1d<double, 3> damages{damage(r_stress[0]), damage(r_stress[1]), damage(r_stress[2])};
        const auto reference = OrthotropicDamageStress(r_stress, damages);
        for (const auto& r_axes : OrthotropicDamageAxes()) {
            KRATOS_EXPECT_VECTOR_NEAR(OrthotropicDamageTester("Rankine").CalculatePrincipal(r_stress, r_axes), reference, 1.0e-7);
        }
    }
}

/**
* Check that the damage is kept on unloading, and the tangent matrix
*/
KRATOS_TEST_CASE_IN_SUITE(OrthotropicDamageUnloading, KratosConstitutiveLawsFastSuite)
{
    const auto axes = OrthotropicDamageAxes()[1]; // Rotated, so there is shear
    const array_1d<double, 3> elastic_stress{5.0, 3.0, -1.0};
    for (const auto& r_criterion : OrthotropicCriteria) {
        OrthotropicDamageTester law(r_criterion);
        const auto stress = law.CalculatePrincipal(elastic_stress, axes, true);
        for (const double factor : {0.7, 0.2, 0.9, 1.0}) {
            const array_1d<double, 3> reference = factor * stress;
            KRATOS_EXPECT_VECTOR_NEAR(law.CalculatePrincipal(factor * elastic_stress, axes, true), reference, 1.0e-7);
        }

        for (const double factor : {0.5, 1.3}) { // Unloading and loading
            Tensor stress_tensor = ZeroMatrix(3, 3);
            for (std::size_t i = 0; i < 3; ++i) stress_tensor(i, i) = factor * elastic_stress[i];
            stress_tensor = prod(Tensor(prod(axes, stress_tensor)), trans(axes));
            const Vector strain = OrthotropicDamageTester::ElasticStrain(stress_tensor);
            Matrix tangent;
            law.Calculate(strain, false, &tangent);
            for (std::size_t j = 0; j < 6; ++j) {
                const double delta = 1.0e-8;
                Vector strain_plus = strain, strain_minus = strain;
                strain_plus[j] += delta;
                strain_minus[j] -= delta;
                const Vector derivative = (law.Calculate(strain_plus) - law.Calculate(strain_minus)) / (2.0 * delta);
                for (std::size_t i = 0; i < 6; ++i) {
                    KRATOS_EXPECT_NEAR(tangent(i, j), derivative[i], 0.5) << r_criterion << " " << factor << " " << i << " " << j;
                }
            }
        }
    }
}

/**
* Check that a very small lateral tension does not damage the material under a strong compression, and that there is no jump
*/
KRATOS_TEST_CASE_IN_SUITE(OrthotropicDamageCompressionWithSmallTension, KratosConstitutiveLawsFastSuite)
{
    const Tensor axes = IdentityMatrix(3);
    for (const auto& r_criterion : OrthotropicCriteria) {
        const array_1d<double, 3> elastic_stress{1.0e-3, 1.0e-3, -5.0};
        OrthotropicDamageTester law(r_criterion);
        law.CalculatePrincipal(elastic_stress, axes, true);
        KRATOS_EXPECT_VECTOR_NEAR(law.CalculatePrincipal(elastic_stress, axes), elastic_stress, 1.0e-7);

        // The stress changes in small steps if the lateral tension does
        array_1d<double, 3> previous_stress = elastic_stress;
        for (std::size_t i = 1; i <= 400; ++i) {
            const array_1d<double, 3> stress = OrthotropicDamageTester(r_criterion).CalculatePrincipal(array_1d<double, 3>{0.01 * i, 0.0, -5.0}, axes);
            KRATOS_EXPECT_NEAR(norm_2(stress - previous_stress), 0.0, 0.1) << r_criterion << i << std::endl;
            previous_stress = stress;
        }
    }
}

} // namespace Kratos::Testing
