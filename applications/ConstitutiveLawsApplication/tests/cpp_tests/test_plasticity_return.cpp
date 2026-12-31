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

// Yield surfaces
#include "custom_constitutive/auxiliary_files/yield_surfaces/von_mises_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/tresca_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/drucker_prager_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/mohr_coulomb_yield_surface.h"
#include "custom_constitutive/auxiliary_files/yield_surfaces/modified_mohr_coulomb_yield_surface.h"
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

/// Compares the derivatives with finite differences. The friction and dilatancy angles are the same, so the flow is associated
template<class TYieldSurface>
void CheckDerivatives(const std::string& rName)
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

            const double perturbation = 1.0e-6;
            for (std::size_t i = 0; i < 6; ++i) {
                StressType stress_1 = r_stress, stress_2 = r_stress;
                stress_1[i] -= perturbation;
                stress_2[i] += perturbation;
                reference[i] = (tester.CalculateEquivalentStress<TYieldSurface>(stress_2) - tester.CalculateEquivalentStress<TYieldSurface>(stress_1)) / (2.0 * perturbation);
            }
            KRATOS_EXPECT_NEAR(norm_2(f_flux - reference) / norm_2(reference), 0.0, 1.0e-6) << rName << " yield surface " << r_stress << std::endl;
            KRATOS_EXPECT_NEAR(norm_2(g_flux - reference) / norm_2(reference), 0.0, 1.0e-6) << rName << " plastic potential " << r_stress << std::endl;
        }
    }
}

/// The stress must be on the yield surface. If it has no corners, the principal stresses must be in the same order as the elastic ones
template<class TYieldSurface>
void CheckReturn(const std::string& rName, const std::string& rPotential, const double DilatancyAngle, const bool HasCorners)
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

                if (!HasCorners && r_direction[3] == 0.0) {
                    for (std::size_t i = 0; i < 3; ++i) {
                        const std::size_t j = (i + 1) % 3;
                        const double sign = r_direction[i] > r_direction[j] ? 1.0 : -1.0;
                        KRATOS_EXPECT_GT(sign * (stress[i] - stress[j]), -1.0e-4) << law << rName << factor << r_direction << stress << std::endl;
                    }
                }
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
    CheckDerivatives<ThermalMohrCoulombYieldSurface<MohrCoulombPlasticPotential<6>>>("ThermalMohrCoulomb");
}

/**
* Check that the stress is returned to the yield surface, in small and large steps
*/
KRATOS_TEST_CASE_IN_SUITE(PlasticityReturnToYieldSurface, KratosConstitutiveLawsFastSuite)
{
    for (const double dilatancy : {32.0, 16.0}) {
        CheckReturn<VonMisesYieldSurface<VonMisesPlasticPotential<6>>>("VonMises", "VonMises", dilatancy, false);
        CheckReturn<TrescaYieldSurface<TrescaPlasticPotential<6>>>("Tresca", "Tresca", dilatancy, true);
        CheckReturn<DruckerPragerYieldSurface<DruckerPragerPlasticPotential<6>>>("DruckerPrager", "DruckerPrager", dilatancy, false);
        CheckReturn<MohrCoulombYieldSurface<MohrCoulombPlasticPotential<6>>>("MohrCoulomb", "MohrCoulomb", dilatancy, true);
        CheckReturn<ModifiedMohrCoulombYieldSurface<ModifiedMohrCoulombPlasticPotential<6>>>("ModifiedMohrCoulomb", "ModifiedMohrCoulomb", dilatancy, true);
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

} // namespace Kratos::Testing
