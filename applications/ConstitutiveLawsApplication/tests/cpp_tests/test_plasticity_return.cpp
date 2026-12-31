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

// Project includes
#include "geometries/tetrahedra_3d_4.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

// Plastic potentials
#include "custom_constitutive/auxiliary_files/plastic_potentials/von_mises_plastic_potential.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/tresca_plastic_potential.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/drucker_prager_plastic_potential.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/mohr_coulomb_plastic_potential.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/modified_mohr_coulomb_plastic_potential.h"
#include "custom_constitutive/auxiliary_files/plastic_potentials/rankine_plastic_potential.h"

// Yield surfaces
#include "custom_constitutive/auxiliary_files/yield_surfaces/von_mises_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/tresca_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/drucker_prager_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/mohr_coulomb_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/modified_mohr_coulomb_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/rankine_yield_surface.h"
#include "custom_constitutive/thermal/auxiliary_files/thermal_yield_surfaces/thermal_mohr_coulomb_yield_surface.h"

namespace Kratos::Testing
{
namespace
{

using UtilitiesType = AdvancedConstitutiveLawUtilities<6>;
using StressType = array_1d<double, 6>;

constexpr double YoungModulus = 1000.0;
constexpr double PoissonRatio = 0.3;

/// Geometry, properties and stress evaluation of the plasticity laws with perfect plasticity
class PlasticityTester
{
public:
    PlasticityTester(const double YieldCompression = 1.0, const double DilatancyAngle = 32.0)
    {
        mProperties.SetValue(YOUNG_MODULUS, YoungModulus);
        mProperties.SetValue(POISSON_RATIO, PoissonRatio);
        mProperties.SetValue(YIELD_STRESS_TENSION, 1.0);
        mProperties.SetValue(YIELD_STRESS_COMPRESSION, YieldCompression);
        mProperties.SetValue(FRICTION_ANGLE, 32.0);
        mProperties.SetValue(DILATANCY_ANGLE, DilatancyAngle);
        mProperties.SetValue(COHESION, 1.0);
        mProperties.SetValue(FRACTURE_ENERGY, 1.0e6);
        mProperties.SetValue(SOFTENING_TYPE, 1);
        mProperties.SetValue(HARDENING_CURVE, 3); // Perfect plasticity
        mProperties.SetValue(KINEMATIC_HARDENING_TYPE, 0);
        mProperties.SetValue(KINEMATIC_PLASTICITY_PARAMETERS, Vector(1, 1.0e-6));
    }

    /// The stress after a single step with the strain of the given elastic stress
    StressType CalculateStress(const std::string& rLawName, const StressType& rElasticStress)
    {
        auto p_law = KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone();
        p_law->InitializeMaterial(mProperties, mGeometry, mShapeFunctions);

        Vector strain(6), stress = ZeroVector(6);
        Matrix D = ZeroMatrix(6, 6);
        const double trace = rElasticStress[0] + rElasticStress[1] + rElasticStress[2];
        for (std::size_t i = 0; i < 6; ++i) {
            strain[i] = (i < 3 ? (1.0 + PoissonRatio) * rElasticStress[i] - PoissonRatio * trace : 2.0 * (1.0 + PoissonRatio) * rElasticStress[i]) / YoungModulus;
        }
        ConstitutiveLaw::Parameters parameters(mGeometry, mProperties, mProcessInfo);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        parameters.SetShapeFunctionsValues(mShapeFunctions);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        parameters.SetConstitutiveMatrix(D);
        p_law->CalculateMaterialResponseCauchy(parameters);
        return stress;
    }

    template<class TYieldSurface>
    double CalculateEquivalentStress(const StressType& rStress)
    {
        const Vector strain = ZeroVector(6);
        StressType stress = rStress;
        double equivalent_stress;
        ConstitutiveLaw::Parameters parameters(mGeometry, mProperties, mProcessInfo);
        TYieldSurface::CalculateEquivalentStress(stress, strain, equivalent_stress, parameters);
        return equivalent_stress;
    }

    template<class TYieldSurface>
    double CalculateThreshold()
    {
        double threshold;
        ConstitutiveLaw::Parameters parameters(mGeometry, mProperties, mProcessInfo);
        TYieldSurface::GetInitialUniaxialThreshold(parameters, threshold);
        return threshold;
    }

    Properties mProperties;
    ProcessInfo mProcessInfo;
    Vector mShapeFunctions = Vector(4, 0.25);
    Tetrahedra3D4<Node> mGeometry = Tetrahedra3D4<Node>(
        Kratos::make_intrusive<Node>(1, 0.0, 0.0, 0.0), Kratos::make_intrusive<Node>(2, 1.0, 0.0, 0.0),
        Kratos::make_intrusive<Node>(3, 0.0, 1.0, 0.0), Kratos::make_intrusive<Node>(4, 0.0, 0.0, 1.0));
};

/// Rotation of 0.5 radians around Z, and 0.3 around X
StressType RotateStress(const StressType& rStress)
{
    BoundedMatrix<double, 3, 3> rotation_z = IdentityMatrix(3), rotation_x = IdentityMatrix(3);
    rotation_z(0, 0) = rotation_z(1, 1) = std::cos(0.5);
    rotation_z(1, 0) = std::sin(0.5);
    rotation_z(0, 1) = -rotation_z(1, 0);
    rotation_x(1, 1) = rotation_x(2, 2) = std::cos(0.3);
    rotation_x(2, 1) = std::sin(0.3);
    rotation_x(1, 2) = -rotation_x(2, 1);
    const Matrix rotation = prod(rotation_z, rotation_x);
    const Matrix auxiliary = prod(rotation, MathUtils<double>::StressVectorToTensor(rStress));
    const Matrix rotated_stress = prod(auxiliary, trans(rotation));
    return MathUtils<double>::StressTensorToVector(rotated_stress, 6);
}

/// Compares the derivatives with finite differences. The friction and dilatancy angles are the same, so the flow is associated
template<class TYieldSurface>
void CheckDerivatives(const std::string& rName, const double Perturbation = 1.0e-6, const double Tolerance = 1.0e-6)
{
    // With shear in all the planes, at both corners (tension and compression), and with other angles in between
    const std::vector<StressType> stresses{StressType{1.0, 0.35, -0.5, 0.2, 0.3, -0.4}, StressType{1.0, 0.0, -0.8, 0.0, 0.0, 0.0}, StressType{1.0, 0.05, -1.2, 0.1, 0.3, 0.2},
        StressType{1.0, 0.0, 0.0, 0.0, 0.0, 0.0}, StressType{-1.0, 0.0, 0.0, 0.0, 0.0, 0.0}, StressType{1.0, 1.0, 0.2, 0.0, 0.0, 0.0}, StressType{-3.0, -1.0, -2.5, 0.2, -0.3, 0.4}};

    for (const double yield_compression : {1.0, 3.0}) {
        PlasticityTester tester(yield_compression);
        for (const auto& r_stress : stresses) {
            double I1, J2;
            StressType deviator, f_flux, g_flux, reference;
            UtilitiesType::CalculateI1Invariant(r_stress, I1);
            UtilitiesType::CalculateJ2Invariant(r_stress, I1, deviator, J2);
            ConstitutiveLaw::Parameters parameters(tester.mGeometry, tester.mProperties, tester.mProcessInfo);
            parameters.SetShapeFunctionsValues(tester.mShapeFunctions);
            TYieldSurface::CalculateYieldSurfaceDerivative(r_stress, deviator, J2, f_flux, parameters);
            TYieldSurface::CalculatePlasticPotentialDerivative(r_stress, deviator, J2, g_flux, parameters);

            for (std::size_t i = 0; i < 6; ++i) {
                StressType stress_1 = r_stress, stress_2 = r_stress;
                stress_1[i] -= Perturbation;
                stress_2[i] += Perturbation;
                reference[i] = (tester.CalculateEquivalentStress<TYieldSurface>(stress_2) - tester.CalculateEquivalentStress<TYieldSurface>(stress_1)) / (2.0 * Perturbation);
            }
            KRATOS_EXPECT_NEAR(norm_2(f_flux - reference) / norm_2(reference), 0.0, Tolerance) << rName << " yield surface " << r_stress << std::endl;
            KRATOS_EXPECT_NEAR(norm_2(g_flux - reference) / norm_2(reference), 0.0, Tolerance) << rName << " plastic potential " << r_stress << std::endl;
        }
    }
}

/// The stress must be on the yield surface, with the principal stresses in the same order as the elastic ones, and it must not depend on the axes
template<class TYieldSurface>
void CheckReturn(const std::string& rName, const std::string& rPotential, const double DilatancyAngle)
{
    const std::vector<StressType> directions{StressType{1.0, 0.0, 0.0, 0.0, 0.0, 0.0}, StressType{-1.0, 0.0, 0.0, 0.0, 0.0, 0.0}, StressType{1.0, 1.0, 0.0, 0.0, 0.0, 0.0},
        StressType{1.0, 0.5, 0.0, 0.0, 0.0, 0.0}, StressType{1.0, 0.5, -0.5, 0.0, 0.0, 0.0}, StressType{1.0, -1.0, 0.0, 0.0, 0.0, 0.0}, StressType{1.0, 0.8, 0.5, 0.0, 0.0, 0.0},
        StressType{1.0, 1.0, 0.9, 0.0, 0.0, 0.0}, StressType{1.0, 1.0, 1.0, 0.0, 0.0, 0.0}, StressType{0.0, 0.0, 0.0, 0.3, 0.5, 1.0}, StressType{1.0, 0.7, 0.3, 0.2, 0.3, 0.4}};

    PlasticityTester tester(1.0, DilatancyAngle);
    const double threshold = tester.CalculateThreshold<TYieldSurface>();
    for (const std::string law : {"SmallStrainIsotropicPlasticity3D", "SmallStrainKinematicPlasticity3D"}) {
        for (const double factor : {1.5, 3.0, 10.0, 50.0}) {
            for (const auto& r_direction : directions) {
                const StressType elastic_stress = factor * r_direction;
                const StressType stress = tester.CalculateStress(law + rName + rPotential, elastic_stress);
                if (tester.CalculateEquivalentStress<TYieldSurface>(elastic_stress) < threshold) { // It is elastic
                    KRATOS_EXPECT_VECTOR_NEAR(stress, elastic_stress, 1.0e-9);
                    continue;
                }
                const double equivalent_stress = tester.CalculateEquivalentStress<TYieldSurface>(stress);
                KRATOS_EXPECT_NEAR(equivalent_stress / threshold, 1.0, 1.0e-3) << law << rName << factor << r_direction << stress << std::endl;

                if (r_direction[3] == 0.0) {
                    for (std::size_t i = 0; i < 3; ++i) {
                        const std::size_t j = (i + 1) % 3;
                        const double sign = r_direction[i] > r_direction[j] ? 1.0 : -1.0;
                        KRATOS_EXPECT_GT(sign * (stress[i] - stress[j]), -1.0e-4) << law << rName << factor << r_direction << stress << std::endl;
                    }
                }

                const StressType rotated_stress = tester.CalculateStress(law + rName + rPotential, RotateStress(elastic_stress));
                KRATOS_EXPECT_NEAR(norm_2(rotated_stress - RotateStress(stress)), 0.0, 1.0e-3 * threshold) << law << rName << factor << r_direction << stress << std::endl;
            }
        }
    }
}

}

/**
* Check the derivatives of the yield surfaces and plastic potentials with finite differences
*/
KRATOS_TEST_CASE_IN_SUITE(PlasticityYieldSurfaceDerivatives, KratosConstitutiveLawsFastSuite)
{
    CheckDerivatives<VonMisesYieldSurface<VonMisesPlasticPotential<6>>>("VonMises");
    CheckDerivatives<TrescaYieldSurface<TrescaPlasticPotential<6>>>("Tresca");
    CheckDerivatives<DruckerPragerYieldSurface<DruckerPragerPlasticPotential<6>>>("DruckerPrager");
    CheckDerivatives<MohrCoulombYieldSurface<MohrCoulombPlasticPotential<6>>>("MohrCoulomb");
    CheckDerivatives<ModifiedMohrCoulombYieldSurface<ModifiedMohrCoulombPlasticPotential<6>>>("ModifiedMohrCoulomb");
    CheckDerivatives<RankineYieldSurface<RankinePlasticPotential<6>>>("Rankine", 1.0e-3, 1.0e-4); // The principal stresses have an error of about 1.0e-8 when two of them are equal
    CheckDerivatives<ThermalMohrCoulombYieldSurface<MohrCoulombPlasticPotential<6>>>("ThermalMohrCoulomb");
}

/**
* Check that the stress is returned to the yield surface, in small and large steps
*/
KRATOS_TEST_CASE_IN_SUITE(PlasticityReturnToYieldSurface, KratosConstitutiveLawsFastSuite)
{
    for (const double dilatancy : {32.0, 16.0}) {
        CheckReturn<VonMisesYieldSurface<VonMisesPlasticPotential<6>>>("VonMises", "VonMises", dilatancy);
        CheckReturn<TrescaYieldSurface<TrescaPlasticPotential<6>>>("Tresca", "Tresca", dilatancy);
        CheckReturn<DruckerPragerYieldSurface<DruckerPragerPlasticPotential<6>>>("DruckerPrager", "DruckerPrager", dilatancy);
        CheckReturn<MohrCoulombYieldSurface<MohrCoulombPlasticPotential<6>>>("MohrCoulomb", "MohrCoulomb", dilatancy);
        CheckReturn<ModifiedMohrCoulombYieldSurface<ModifiedMohrCoulombPlasticPotential<6>>>("ModifiedMohrCoulomb", "ModifiedMohrCoulomb", dilatancy);
    }
}

/**
* Check that a strong tension is returned to the apex, where the pressure is known
*/
KRATOS_TEST_CASE_IN_SUITE(PlasticityReturnToApex, KratosConstitutiveLawsFastSuite)
{
    const double sin_phi = std::sin(32.0 * Globals::Pi / 180.0);
    const double mohr_coulomb_apex = std::sqrt(1.0 - sin_phi * sin_phi) / sin_phi; // Cohesion / tan(friction angle)
    const double drucker_prager_apex = (3.0 + sin_phi) / (6.0 * sin_phi);          // With the yield stress in tension equal to 1

    PlasticityTester tester;
    for (const std::string law : {"SmallStrainIsotropicPlasticity3D", "SmallStrainKinematicPlasticity3D"}) {
        for (const double lateral : {1.0, 0.9}) {
            for (const double factor : {3.0, 10.0, 50.0}) {
                const StressType elastic_stress{factor, factor, lateral * factor, 0.0, 0.0, 0.0};
                for (const auto& [name, apex] : {std::pair{"MohrCoulombMohrCoulomb", mohr_coulomb_apex}, std::pair{"DruckerPragerDruckerPrager", drucker_prager_apex}}) {
                    const StressType stress = tester.CalculateStress(law + name, elastic_stress);
                    const StressType reference{apex, apex, apex, 0.0, 0.0, 0.0};
                    KRATOS_EXPECT_VECTOR_NEAR(stress, reference, 1.0e-3);
                    const StressType rotated_stress = tester.CalculateStress(law + name, RotateStress(elastic_stress));
                    KRATOS_EXPECT_VECTOR_NEAR(rotated_stress, reference, 1.0e-3);
                }
            }
        }
    }
}

/**
* Check that the Modified Mohr-Coulomb laws yield (and damage) with pure shear, where the mean stress is null
*/
KRATOS_TEST_CASE_IN_SUITE(ModifiedMohrCoulombPureShear, KratosConstitutiveLawsFastSuite)
{
    using YieldSurfaceType = ModifiedMohrCoulombYieldSurface<ModifiedMohrCoulombPlasticPotential<6>>;
    PlasticityTester tester(3.0);
    const double threshold = tester.CalculateThreshold<YieldSurfaceType>();
    const StressType shear{1.0, -1.0, 0.0, 0.0, 0.0, 0.0}, near_shear{1.0, -1.0 + 1.0e-9, 0.0, 0.0, 0.0, 0.0};

    const double equivalent_stress = tester.CalculateEquivalentStress<YieldSurfaceType>(shear);
    KRATOS_EXPECT_NEAR(equivalent_stress, tester.CalculateEquivalentStress<YieldSurfaceType>(near_shear), 1.0e-6);

    const double shear_strength = threshold / equivalent_stress;
    for (const std::string law : {"SmallStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb", "SmallStrainIsotropicDamage3DModifiedMohrCoulomb"}) {
        const StressType elastic_stress = 0.99 * shear_strength * shear;
        KRATOS_EXPECT_VECTOR_NEAR(tester.CalculateStress(law, elastic_stress), elastic_stress, 1.0e-9);
        const StressType stress = tester.CalculateStress(law, StressType(1.2 * shear_strength * shear));
        KRATOS_EXPECT_NEAR(tester.CalculateEquivalentStress<YieldSurfaceType>(stress) / threshold, 1.0, 1.0e-3);
    }
}

/**
* Check that the thermal Mohr-Coulomb surface has the same threshold as the normal one, for any friction angle
*/
KRATOS_TEST_CASE_IN_SUITE(ThermalMohrCoulombInitialThreshold, KratosConstitutiveLawsFastSuite)
{
    PlasticityTester tester;
    for (const double friction_angle : {15.0, 32.0, 45.0}) {
        tester.mProperties.SetValue(FRICTION_ANGLE, friction_angle);
        KRATOS_EXPECT_NEAR(tester.CalculateThreshold<ThermalMohrCoulombYieldSurface<MohrCoulombPlasticPotential<6>>>(),
            std::cos(friction_angle * Globals::Pi / 180.0), 1.0e-12);
    }
}

/**
* Check that a large step is returned to the corner of the yield surface, compared with the exact solution
*/
KRATOS_TEST_CASE_IN_SUITE(PlasticityReturnToCorner, KratosConstitutiveLawsFastSuite)
{
    const StressType elastic_stress{10.0, 5.0, -5.0, 0.0, 0.0, 0.0};
    const double shear_modulus = YoungModulus / (2.0 * (1.0 + PoissonRatio));
    const double lame_modulus = YoungModulus * PoissonRatio / ((1.0 + PoissonRatio) * (1.0 - 2.0 * PoissonRatio));

    for (const double dilatancy : {32.0, 16.0}) {
        PlasticityTester tester(1.0, dilatancy);

        // The yield surface is (1 + sin_phi) * s1 - (1 - sin_phi) * s3 = strength, and Tresca has null angles. The sum of both
        // plastic multipliers is obtained with the average of the two largest stresses, which are equal at the corner
        auto corner_stress = [&](const double SinPhi, const double SinPsi, const double Strength) {
            const double average = 0.5 * (elastic_stress[0] + elastic_stress[1]);
            const double average_slope = shear_modulus * (1.0 + SinPsi) + 2.0 * lame_modulus * SinPsi;
            const double minimum_slope = -2.0 * shear_modulus * (1.0 - SinPsi) + 2.0 * lame_modulus * SinPsi;
            const double multiplier = ((1.0 + SinPhi) * average - (1.0 - SinPhi) * elastic_stress[2] - Strength) / ((1.0 + SinPhi) * average_slope - (1.0 - SinPhi) * minimum_slope);
            const double maximum = average - multiplier * average_slope;
            return StressType{maximum, maximum, elastic_stress[2] - multiplier * minimum_slope, 0.0, 0.0, 0.0};
        };
        const double phi = 32.0 * Globals::Pi / 180.0, psi = dilatancy * Globals::Pi / 180.0;
        const StressType tresca_reference = corner_stress(0.0, 0.0, 1.0);
        const StressType mohr_coulomb_reference = corner_stress(std::sin(phi), std::sin(psi), 2.0 * std::cos(phi));

        for (const std::string law : {"SmallStrainIsotropicPlasticity3D", "SmallStrainKinematicPlasticity3D"}) {
            KRATOS_EXPECT_VECTOR_NEAR(tester.CalculateStress(law + "TrescaTresca", elastic_stress), tresca_reference, 1.0e-3);
            KRATOS_EXPECT_VECTOR_NEAR(tester.CalculateStress(law + "MohrCoulombMohrCoulomb", elastic_stress), mohr_coulomb_reference, 1.0e-3);
        }
    }
}

/**
* Check the Modified Mohr-Coulomb plasticity without dilatancy
*/
KRATOS_TEST_CASE_IN_SUITE(ModifiedMohrCoulombZeroDilatancy, KratosConstitutiveLawsFastSuite)
{
    using YieldSurfaceType = ModifiedMohrCoulombYieldSurface<ModifiedMohrCoulombPlasticPotential<6>>;
    for (const double yield_compression : {1.0, 3.0}) {
        PlasticityTester tester(yield_compression, 0.0);
        const double threshold = tester.CalculateThreshold<YieldSurfaceType>();
        for (const auto& r_stress : {StressType{4.0, 0.0, 0.0, 0.0, 0.0, 0.0}, StressType{-4.0, 0.0, 0.0, 0.0, 0.0, 0.0}, StressType{2.0, 0.5, -3.0, 0.4, 0.3, 0.2}}) {
            const StressType stress = tester.CalculateStress("SmallStrainIsotropicPlasticity3DModifiedMohrCoulombModifiedMohrCoulomb", r_stress);
            KRATOS_EXPECT_NEAR(tester.CalculateEquivalentStress<YieldSurfaceType>(stress) / threshold, 1.0, 1.0e-3) << r_stress << stress << std::endl;
            KRATOS_EXPECT_NEAR(stress[0] + stress[1] + stress[2], r_stress[0] + r_stress[1] + r_stress[2], 1.0e-6); // There is no plastic volume change
        }
    }
}

} // namespace Kratos::Testing
