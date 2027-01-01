// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once
// System includes
#include <algorithm>
#include <cmath>

// Application includes
#include "custom_utilities/logarithmic_strain_utilities.h"
#include "tests/cpp_tests/constitutive_laws_fast_suite.h"

namespace Kratos::Testing
{

namespace
{
    using LogUtilities = LogarithmicStrainUtilities;

    /// Symmetric deformation gradient of a Green-Lagrange strain
    LogUtilities::Tensor CalculateStretch(const LogUtilities::VoigtVector& rGreenLagrange)
    {
        LogUtilities::Tensor right_cauchy_green;
        for (std::size_t i = 0; i < 3; ++i) right_cauchy_green(i, i) = 1.0 + 2.0 * rGreenLagrange[i];
        right_cauchy_green(0, 1) = right_cauchy_green(1, 0) = rGreenLagrange[3];
        right_cauchy_green(1, 2) = right_cauchy_green(2, 1) = rGreenLagrange[4];
        right_cauchy_green(0, 2) = right_cauchy_green(2, 0) = rGreenLagrange[5];
        std::array<double, 3> values;
        LogUtilities::Tensor vectors, stretch = ZeroMatrix(3, 3);
        LogUtilities::CalculateEigenSystem(right_cauchy_green, values, vectors);
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) stretch(i, j) += std::sqrt(values[a]) * vectors(i, a) * vectors(j, a);
            }
        }
        return stretch;
    }

    void CheckDerivatives(const LogUtilities::VoigtVector& rGreenLagrange)
    {
        LogUtilities::VoigtVector stress;
        const double stress_values[] = {1.0, -0.5, 0.3, 0.7, -0.2, 0.4};
        std::copy(stress_values, stress_values + 6, stress.begin());

        const auto kinematics = LogUtilities::CalculateKinematics(CalculateStretch(rGreenLagrange));
        const auto geometric_tangent = LogUtilities::CalculateGeometricTangent(kinematics, stress);
        const double perturbation = 1.0e-5;
        for (std::size_t j = 0; j < 6; ++j) {
            LogUtilities::VoigtVector strain = rGreenLagrange;
            strain[j] += perturbation;
            const auto upper = LogUtilities::CalculateKinematics(CalculateStretch(strain));
            strain[j] -= 2.0 * perturbation;
            const auto lower = LogUtilities::CalculateKinematics(CalculateStretch(strain));
            for (std::size_t i = 0; i < 6; ++i) {
                KRATOS_EXPECT_NEAR(kinematics.Projection(i, j), (upper.Strain[i] - lower.Strain[i]) / (2.0 * perturbation), 1.0e-8);
                double derivative = 0.0;
                for (std::size_t k = 0; k < 6; ++k) derivative += stress[k] * (upper.Projection(k, i) - lower.Projection(k, i)) / (2.0 * perturbation);
                KRATOS_EXPECT_NEAR(geometric_tangent(i, j), derivative, 1.0e-8);
            }
        }
    }

    LogUtilities::VoigtVector CreateStrain(const double XX, const double YY, const double ZZ, const double XY, const double YZ, const double XZ)
    {
        LogUtilities::VoigtVector strain;
        strain[0] = XX; strain[1] = YY; strain[2] = ZZ; strain[3] = XY; strain[4] = YZ; strain[5] = XZ;
        return strain;
    }
}

KRATOS_TEST_CASE_IN_SUITE(LogarithmicStrainDividedDifferences, KratosConstitutiveLawsFastSuite)
{
    KRATOS_EXPECT_NEAR(LogUtilities::FirstDividedDifference(2.0, 1.0), 0.5 * std::log(2.0), 1.0e-15);
    KRATOS_EXPECT_NEAR(LogUtilities::FirstDividedDifference(1.5, 1.5), 1.0 / 3.0, 1.0e-15);
    KRATOS_EXPECT_NEAR(LogUtilities::FirstDividedDifference(1.0 + 1.0e-9, 1.0), 0.5 - 0.25e-9, 1.0e-15);
    KRATOS_EXPECT_NEAR(LogUtilities::SecondDividedDifference(1.5, 1.5, 1.5), -1.0 / 9.0, 1.0e-15);
    KRATOS_EXPECT_NEAR(LogUtilities::SecondDividedDifference(1.0, 2.0, 1.0), 0.5 * std::log(2.0) - 0.5, 1.0e-15);
    // Both sides of the change from the series to the formula
    for (const double separation : {0.0199, 0.0203}) {
        const long double a = 1.0L, b = 1.0L + 0.4L * separation, c = 1.0L + separation;
        const long double exact = 0.5L * ((std::log(c) - std::log(b)) / (c - b) - (std::log(b) - std::log(a)) / (b - a)) / (c - a);
        KRATOS_EXPECT_NEAR(LogUtilities::SecondDividedDifference(c, a, b), static_cast<double>(exact), 2.0e-13);
    }
}

KRATOS_TEST_CASE_IN_SUITE(LogarithmicStrainDerivatives, KratosConstitutiveLawsFastSuite)
{
    CheckDerivatives(CreateStrain(0.3, -0.2, 0.1, 0.25, -0.15, 0.1));      // Different eigenvalues
    CheckDerivatives(CreateStrain(0.3, 0.3, 0.1, 0.0, 0.0, 0.0));          // Two equal
    CheckDerivatives(CreateStrain(0.2, 0.2, 0.2, 0.0, 0.0, 0.0));          // Three equal
    CheckDerivatives(CreateStrain(0.0, 0.0, 0.0, 0.0, 0.0, 0.0));          // No strain
    CheckDerivatives(CreateStrain(0.3, 0.3 + 1.0e-9, 0.1, 0.0, 0.0, 0.0)); // Almost equal
    CheckDerivatives(CreateStrain(0.3, 0.301, 0.302, 1.0e-3, 0.0, 2.0e-3));
}

KRATOS_TEST_CASE_IN_SUITE(LogarithmicStrainRotation, KratosConstitutiveLawsFastSuite)
{
    // The strain does not depend on the rotation, and the one of a simple shear is known
    LogUtilities::Tensor F = IdentityMatrix(3);
    F(0, 1) = 0.8;
    const auto shear = LogUtilities::CalculateKinematics(F);
    // The largest principal value is asinh(gamma / 2)
    LogUtilities::Tensor strain_tensor = ZeroMatrix(3, 3);
    strain_tensor(0, 0) = shear.Strain[0]; strain_tensor(1, 1) = shear.Strain[1];
    strain_tensor(0, 1) = strain_tensor(1, 0) = 0.5 * shear.Strain[3];
    std::array<double, 3> values;
    LogUtilities::Tensor vectors;
    LogUtilities::CalculateEigenSystem(strain_tensor, values, vectors);
    KRATOS_EXPECT_NEAR(*std::max_element(values.begin(), values.end()), std::asinh(0.4), 1.0e-14);
    KRATOS_EXPECT_NEAR(*std::min_element(values.begin(), values.end()), -std::asinh(0.4), 1.0e-14);

    LogUtilities::Tensor rotation = ZeroMatrix(3, 3);
    rotation(0, 0) = rotation(1, 1) = std::cos(1.1);
    rotation(1, 0) = std::sin(1.1); rotation(0, 1) = -std::sin(1.1); rotation(2, 2) = 1.0;
    const auto rotated_shear = LogUtilities::CalculateKinematics(prod(rotation, F));
    KRATOS_EXPECT_VECTOR_NEAR(rotated_shear.Strain, shear.Strain, 1.0e-14);
}

} // namespace Kratos::Testing
