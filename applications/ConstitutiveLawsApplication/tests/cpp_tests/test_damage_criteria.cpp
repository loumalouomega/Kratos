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
#include "includes/table_accessor.h"
#include "geometries/quadrilateral_2d_4.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{
namespace
{

/**
* @brief Evaluates a damage law, given the three normal strains and the in-plane shear strain
*/
class DamageLawTester
{
public:
    DamageLawTester(const std::string& rLawName, const double YoungModulus, const double YieldTension, const double YieldCompression,
        const double FractureEnergy, const int SofteningType, const double Size)
        : mpLaw(KratosComponents<ConstitutiveLaw>::Get(rLawName).Clone())
    {
        auto& r_model_part = mModel.CreateModelPart("Main");
        r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
        mpGeometry = Kratos::make_shared<Quadrilateral2D4<Node>>(
            r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0), r_model_part.CreateNewNode(2, Size, 0.0, 0.0),
            r_model_part.CreateNewNode(3, Size, Size, 0.0), r_model_part.CreateNewNode(4, 0.0, Size, 0.0));
        mProperties.SetValue(YOUNG_MODULUS, YoungModulus);
        mProperties.SetValue(POISSON_RATIO, PoissonRatio);
        if (YieldTension == YieldCompression) {
            mProperties.SetValue(YIELD_STRESS, YieldTension);
        }
        mProperties.SetValue(YIELD_STRESS_TENSION, YieldTension);
        mProperties.SetValue(YIELD_STRESS_COMPRESSION, YieldCompression);
        mProperties.SetValue(FRACTURE_ENERGY, FractureEnergy);
        mProperties.SetValue(FRACTURE_ENERGY_COMPRESSION, FractureEnergy);
        mProperties.SetValue(FRICTION_ANGLE, 32.0);
        mProperties.SetValue(DILATANCY_ANGLE, 16.0);
        mProperties.SetValue(COHESION, YieldTension);
        mProperties.SetValue(SOFTENING_TYPE, SofteningType);
        mProperties.SetValue(THERMAL_EXPANSION_COEFFICIENT, 0.0);
        mProperties.SetValue(REFERENCE_TEMPERATURE, 0.0);
        mpLaw->InitializeMaterial(mProperties, *mpGeometry, mShapeFunctions);
    }

    /// Returns the stress (XX, YY, XY), and updates the state of the material
    array_1d<double, 3> Calculate(const double StrainXX, const double StrainYY, const double StrainZZ, const double StrainXY)
    {
        const bool is_3d = mpLaw->GetStrainSize() == 6;
        const std::size_t size = is_3d ? 6 : 3;
        Vector strain(size), stress = ZeroVector(size);
        ConstitutiveLaw::Parameters parameters(*mpGeometry, mProperties, mProcessInfo);
        parameters.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        parameters.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
        parameters.SetShapeFunctionsValues(mShapeFunctions);
        parameters.SetStrainVector(strain);
        parameters.SetStressVector(stress);
        mTangent = ZeroMatrix(size, size);
        parameters.SetConstitutiveMatrix(mTangent);

        auto set_strain = [&]() {
            noalias(strain) = ZeroVector(size);
            strain[0] = StrainXX;
            strain[1] = StrainYY;
            if (is_3d) strain[2] = StrainZZ;
            strain[is_3d ? 3 : 2] = StrainXY;
        };
        set_strain();
        mpLaw->CalculateMaterialResponseCauchy(parameters);
        const array_1d<double, 3> in_plane_stress{stress[0], stress[1], stress[is_3d ? 3 : 2]};
        set_strain();
        mpLaw->FinalizeMaterialResponseCauchy(parameters);
        return in_plane_stress;
    }

    /// The property is multiplied by the factor at a temperature of 100.0 (the reference temperature is 0.0)
    void SetTemperatureTable(const Variable<double>& rVariable, const double Factor)
    {
        Table<double> table;
        table.insert(0.0, mProperties[rVariable]);
        table.insert(100.0, Factor * mProperties[rVariable]);
        mProperties.SetTable(TEMPERATURE, rVariable, table);
        TableAccessor accessor(TEMPERATURE, "node_historical");
        mProperties.SetAccessor(rVariable, accessor.Clone());
    }

    void SetTemperature(const double Temperature)
    {
        for (auto& r_node : *mpGeometry) {
            r_node.FastGetSolutionStepValue(TEMPERATURE) = Temperature;
        }
    }

    static constexpr double PoissonRatio = 0.3;
    Matrix mTangent;

private:
    Model mModel;
    ConstitutiveLaw::Pointer mpLaw;
    Geometry<Node>::Pointer mpGeometry;
    Properties mProperties;
    ProcessInfo mProcessInfo;
    Vector mShapeFunctions = Vector(4, 0.25);
};

}

/**
* Check that the laws with the Simo-Ju criterion can be evaluated without stress, and only with tension or compression
*/
KRATOS_TEST_CASE_IN_SUITE(SimoJuDamageWithoutTensionOrCompression, KratosConstitutiveLawsFastSuite)
{
    std::size_t number_of_laws = 0;
    for (const auto& r_component : KratosComponents<ConstitutiveLaw>::GetComponents()) {
        const std::string& r_name = r_component.first;
        if (r_name.find("Damage") == std::string::npos || r_name.find("SimoJu") == std::string::npos) continue;
        ++number_of_laws;
        for (const double sign : {1.0, -1.0}) {
            for (const double lateral_strain : {-DamageLawTester::PoissonRatio, 1.0}) { // Uniaxial and biaxial
                DamageLawTester law(r_name, 1000.0, 1.0, 1.0, 1.0, 1, 1.0);
                KRATOS_EXPECT_NEAR(norm_2(law.Calculate(0.0, 0.0, 0.0, 0.0)), 0.0, 1.0e-14) << r_name;
                KRATOS_EXPECT_TRUE(std::isfinite(norm_frobenius(law.mTangent)));
                double maximum_stress = 0.0;
                for (std::size_t step = 1; step <= 20; ++step) {
                    const double strain = sign * 2.0e-4 * step;
                    const auto stress = law.Calculate(strain, lateral_strain * strain, -DamageLawTester::PoissonRatio * strain, 0.0);
                    KRATOS_EXPECT_TRUE(std::isfinite(norm_2(stress)));
                    KRATOS_EXPECT_TRUE(std::isfinite(norm_frobenius(law.mTangent)));
                    maximum_stress = std::max(maximum_stress, std::abs(stress[0]));
                }
                KRATOS_EXPECT_GT(maximum_stress, 0.5) << r_name;
            }
        }
    }
    KRATOS_EXPECT_EQ(number_of_laws, 34);
}

/**
* Check that the energy dissipated in tension is the given fracture energy, with the usual values of concrete in SI units
*/
KRATOS_TEST_CASE_IN_SUITE(DamageFractureEnergy, KratosConstitutiveLawsFastSuite)
{
    const double size = 0.1, characteristic_length = 0.5 * std::sqrt(2.0) * size, yield_tension = 3.0e6;
    for (const std::string name : {"SmallStrainIsotropicDamage3DVonMises", "SmallStrainIsotropicDamage3DSimoJu", "SmallStrainIsotropicDamagePlaneStressSimoJu",
            "SmallStrainThermalIsotropicDamage3DSimoJu", "SmallStrainThermalIsotropicDamagePlaneStressSimoJu"}) {
        for (const double strength_ratio : {1.0, 10.0}) {
            // Von Mises does not distinguish tension, and the thermal laws need YIELD_STRESS
            if (strength_ratio != 1.0 && (name.find("SimoJu") == std::string::npos || name.find("Thermal") != std::string::npos)) continue;
            for (const int softening_type : {0, 1}) {
                DamageLawTester law(name, 30.0e9, yield_tension, strength_ratio * yield_tension, 100.0, softening_type, size);
                const std::size_t number_of_steps = 4000;
                const double strain_increment = 8.0e-3 / number_of_steps;
                double energy = 0.0, previous_stress = 0.0, maximum_stress = 0.0;
                for (std::size_t step = 1; step <= number_of_steps; ++step) {
                    const double strain = strain_increment * step;
                    const double lateral_strain = -DamageLawTester::PoissonRatio * strain;
                    const double stress = law.Calculate(strain, lateral_strain, lateral_strain, 0.0)[0];
                    energy += 0.5 * (stress + previous_stress) * strain_increment;
                    maximum_stress = std::max(maximum_stress, stress);
                    previous_stress = stress;
                }
                KRATOS_EXPECT_RELATIVE_NEAR(maximum_stress, yield_tension, 0.02);
                KRATOS_EXPECT_NEAR(energy * characteristic_length, 100.0, 1.0) << name << " " << strength_ratio << " " << softening_type;
            }
        }
    }
}

/**
* Check that the three principal stresses are considered in the Simo-Ju criterion
*/
KRATOS_TEST_CASE_IN_SUITE(SimoJuEquivalentStress, KratosConstitutiveLawsFastSuite)
{
    Geometry<Node> geometry;
    ProcessInfo process_info;
    Properties properties;
    properties.SetValue(YIELD_STRESS_TENSION, 1.0);
    properties.SetValue(YIELD_STRESS_COMPRESSION, 10.0);
    ConstitutiveLaw::Parameters parameters(geometry, properties, process_info);

    array_1d<double, 6> stress = ZeroVector(6);
    stress[0] = 1.0;
    stress[1] = stress[2] = -1.0;
    const Vector strain = stress; // Unit stiffness, so E:S = 3
    double equivalent_stress;
    SimoJuYieldSurface<VonMisesPlasticPotential<6>>::CalculateEquivalentStress(stress, strain, equivalent_stress, parameters);
    // One third of the stress is tension: (1 / 3) * 10 + 2 / 3 = 4
    KRATOS_EXPECT_NEAR(equivalent_stress, 4.0 * std::sqrt(3.0), 1.0e-10);
}

/**
* Check that the plane stress damage laws are equal to the 3D ones without stress through the thickness
*/
KRATOS_TEST_CASE_IN_SUITE(PlaneStressDamageAs3D, KratosConstitutiveLawsFastSuite)
{
    for (const std::string family : {"SmallStrainIsotropicDamage", "SmallStrainThermalIsotropicDamage"}) {
        for (const std::string criterion : {"VonMises", "Rankine", "Tresca", "DruckerPrager", "MohrCoulomb", "ModifiedMohrCoulomb", "SimoJu"}) {
            for (const double yield_compression : {1.0, 3.0}) {
                if (yield_compression != 1.0 && family == "SmallStrainThermalIsotropicDamage") continue; // They need YIELD_STRESS
                // Tension, compression, shear, biaxial tension and compression, and mixed
                for (const auto& r_direction : {array_1d<double, 3>{1.0, -0.3, 0.0}, array_1d<double, 3>{-1.0, 0.3, 0.0}, array_1d<double, 3>{0.0, 0.0, 1.4},
                        array_1d<double, 3>{1.0, 1.0, 0.0}, array_1d<double, 3>{-1.0, -1.0, 0.0}, array_1d<double, 3>{1.0, -0.8, 0.6}, array_1d<double, 3>{1.0, 0.4, 0.4}}) {
                    DamageLawTester plane_stress_law(family + "PlaneStress" + criterion, 1000.0, 1.0, yield_compression, 1.0, 1, 1.0);
                    DamageLawTester law_3d(family + "3D" + criterion, 1000.0, 1.0, yield_compression, 1.0, 1, 1.0);
                    for (std::size_t step = 1; step <= 20; ++step) {
                        const array_1d<double, 3> strain = 2.0e-4 * step * r_direction;
                        const double strain_zz = -DamageLawTester::PoissonRatio / (1.0 - DamageLawTester::PoissonRatio) * (strain[0] + strain[1]);
                        const auto stress = plane_stress_law.Calculate(strain[0], strain[1], strain_zz, strain[2]);
                        const auto stress_3d = law_3d.Calculate(strain[0], strain[1], strain_zz, strain[2]);
                        for (std::size_t i = 0; i < 3; ++i) {
                            KRATOS_EXPECT_NEAR(stress[i], stress_3d[i], 1.0e-6) << family << criterion << " " << yield_compression << " direction " << r_direction;
                        }
                    }
                }
            }
        }
    }
}

/**
* Check that the thermal damage laws, at a constant temperature, are the same as the normal ones with the properties of that temperature
*/
KRATOS_TEST_CASE_IN_SUITE(ThermalDamageAtConstantTemperature, KratosConstitutiveLawsFastSuite)
{
    const double fracture_energy = 0.02, young_factor = 0.5, strength_factor = 0.4, energy_factor = 0.7;
    for (const std::string criterion : {"VonMises", "Rankine", "Tresca", "DruckerPrager", "MohrCoulomb", "ModifiedMohrCoulomb", "SimoJu"}) {
        for (const std::string dimension : {"3D", "PlaneStress"}) {
            DamageLawTester thermal_law("SmallStrainThermalIsotropicDamage" + dimension + criterion, 1000.0, 1.0, 1.0, fracture_energy, 1, 1.0);
            thermal_law.SetTemperatureTable(YOUNG_MODULUS, young_factor);
            thermal_law.SetTemperatureTable(YIELD_STRESS, strength_factor);
            thermal_law.SetTemperatureTable(COHESION, strength_factor);
            thermal_law.SetTemperatureTable(FRACTURE_ENERGY, energy_factor);
            thermal_law.SetTemperature(100.0);
            DamageLawTester law("SmallStrainIsotropicDamage" + dimension + criterion, young_factor * 1000.0, strength_factor, strength_factor, energy_factor * fracture_energy, 1, 1.0);

            // Load, unload and load again
            for (const double factor : {0.3, 0.6, 0.9, 1.0, 1.1, 1.5, 2.0, 1.0, 1.9, 4.0}) {
                const double strain = 1.0e-3 * factor;
                const auto thermal_stress = thermal_law.Calculate(strain, -0.2 * strain, -0.3 * strain, 0.4 * strain);
                const auto stress = law.Calculate(strain, -0.2 * strain, -0.3 * strain, 0.4 * strain);
                KRATOS_EXPECT_NEAR(norm_2(thermal_stress - stress), 0.0, 1.0e-10) << dimension << criterion << factor << thermal_stress << stress << std::endl;
            }
        }
    }
}

} // namespace Kratos::Testing
