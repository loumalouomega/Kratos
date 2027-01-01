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
#include <array>
#include <cmath>
#include <numeric>

// Application includes
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

/**
 * @brief Derivatives of a potential with respect to the logarithms of the principal stretches, e_i = ln(l_i)
 */
struct StretchPotentialDerivatives
{
    double Energy = 0.0;
    std::array<double, 3> Stress{};                     /// tau_i = dW/de_i, principal Kirchhoff stresses
    std::array<std::array<double, 3>, 3> Tangent{};     /// d tau_i / d e_j
    /// (tau_i - tau_j) / (e_i - e_j) of the pairs 01, 12 and 02, with its limit when both stretches are equal
    std::array<double, 3> Slopes{};
};

/**
 * @class StretchPotentialUtilities
 * @ingroup ConstitutiveLawsApplication
 * @brief Functions common to the potentials in powers of the stretches
 */
class StretchPotentialUtilities
{
public:
    /// (exp(x) - 1) / x. It is exact up to rounding errors for any x, as expm1 does not subtract similar numbers
    static double RelativeExponential(const double X)
    {
        return X == 0.0 ? 1.0 : std::expm1(X) / X;
    }

    static void CheckTerms(const Properties& rProperties)
    {
        KRATOS_ERROR_IF_NOT(rProperties.Has(OGDEN_SHEAR_MODULI)) << "OGDEN_SHEAR_MODULI is not defined in the properties." << std::endl;
        KRATOS_ERROR_IF_NOT(rProperties.Has(OGDEN_EXPONENTS)) << "OGDEN_EXPONENTS is not defined in the properties." << std::endl;
        const Vector& r_exponents = rProperties[OGDEN_EXPONENTS];
        KRATOS_ERROR_IF(r_exponents.size() == 0 || rProperties[OGDEN_SHEAR_MODULI].size() != r_exponents.size()) << "OGDEN_SHEAR_MODULI and OGDEN_EXPONENTS must have a value for each term." << std::endl;
        for (const double exponent : r_exponents) KRATOS_ERROR_IF(exponent == 0.0) << "The values of OGDEN_EXPONENTS can not be zero." << std::endl;
    }
};

/**
 * @class OgdenPotential
 * @ingroup ConstitutiveLawsApplication
 * @brief W = sum_k 2 mu_k / a_k^2 (l_1^a_k + l_2^a_k + l_3^a_k - 3), with the isochoric stretches l_i
 * @details The initial shear modulus is the sum of mu_k. In the original paper the coefficients are mu'_k = 2 mu_k / a_k.
 * R.W. Ogden, Large deformation isotropic elasticity - on the correlation of theory and experiment for incompressible
 * rubberlike solids, Proc. R. Soc. Lond. A 326, 1972
 */
class OgdenPotential
{
public:
    static constexpr bool HasVolumetricPart = true;

    static StretchPotentialDerivatives Calculate(const Properties& rProperties, const std::array<double, 3>& rLogStretches)
    {
        const Vector& r_moduli = rProperties[OGDEN_SHEAR_MODULI];
        const Vector& r_exponents = rProperties[OGDEN_EXPONENTS];
        const double mean_strain = (rLogStretches[0] + rLogStretches[1] + rLogStretches[2]) / 3.0;
        StretchPotentialDerivatives result;
        for (std::size_t k = 0; k < r_moduli.size(); ++k) {
            const double a = r_exponents[k], factor = 2.0 * r_moduli[k];
            std::array<double, 3> increments, powers; // l^a - 1, which does not lose digits with small strains, and l^a
            for (std::size_t i = 0; i < 3; ++i) {
                increments[i] = std::expm1(a * (rLogStretches[i] - mean_strain));
                powers[i] = 1.0 + increments[i];
            }
            const double mean_increment = (increments[0] + increments[1] + increments[2]) / 3.0;
            result.Energy += factor / (a * a) * 3.0 * mean_increment;
            for (std::size_t i = 0; i < 3; ++i) {
                result.Stress[i] += factor / a * (increments[i] - mean_increment);
                for (std::size_t j = 0; j < 3; ++j) {
                    result.Tangent[i][j] += factor * ((i == j ? powers[i] : 0.0) - (powers[i] + powers[j] - 1.0 - mean_increment) / 3.0);
                }
                const std::size_t j = i == 2 ? 0 : i + 1;
                result.Slopes[i] += factor * powers[i] * StretchPotentialUtilities::RelativeExponential(a * (rLogStretches[j] - rLogStretches[i]));
            }
        }
        return result;
    }

    /// Initial shear modulus
    static double GetShearModulus(const Properties& rProperties)
    {
        const Vector& r_moduli = rProperties[OGDEN_SHEAR_MODULI];
        return std::accumulate(r_moduli.begin(), r_moduli.end(), 0.0);
    }

    static void Check(const Properties& rProperties)
    {
        StretchPotentialUtilities::CheckTerms(rProperties);
    }
};

/**
 * @class FoamPotential
 * @ingroup ConstitutiveLawsApplication
 * @brief Compressible potential W = sum_k 2 mu_k / a_k^2 [ l_1^a_k + l_2^a_k + l_3^a_k - 3 + (J^(-a_k b_k) - 1) / b_k ]
 * @details b_k = nu_k / (1 - 2 nu_k). With one term nu is the Poisson ratio of the logarithmic strains in uniaxial load at any
 * strain. The change of volume is not in a separate part.
 * R. Hill, Aspects of invariance in solid mechanics, Adv. Appl. Mech. 18, 1978.
 * B. Storakers, On material representation and constitutive branching in finite compressible elasticity, J. Mech. Phys. Solids 34, 1986
 */
class FoamPotential
{
public:
    static constexpr bool HasVolumetricPart = false;

    static StretchPotentialDerivatives Calculate(const Properties& rProperties, const std::array<double, 3>& rLogStretches)
    {
        const Vector& r_moduli = rProperties[OGDEN_SHEAR_MODULI];
        const Vector& r_exponents = rProperties[OGDEN_EXPONENTS];
        const Vector& r_ratios = rProperties[OGDEN_POISSON_RATIOS];
        const double log_J = rLogStretches[0] + rLogStretches[1] + rLogStretches[2];
        StretchPotentialDerivatives result;
        for (std::size_t k = 0; k < r_moduli.size(); ++k) {
            const double a = r_exponents[k], factor = 2.0 * r_moduli[k];
            const double b = r_ratios[k] / (1.0 - 2.0 * r_ratios[k]);
            const double volume_increment = std::expm1(-a * b * log_J); // J^(-a b) - 1
            // With b = 0 the limit of the last term of the energy is -a ln(J)
            result.Energy -= factor / a * log_J * StretchPotentialUtilities::RelativeExponential(-a * b * log_J);
            for (std::size_t i = 0; i < 3; ++i) {
                const double increment = std::expm1(a * rLogStretches[i]);
                result.Energy += factor / (a * a) * increment;
                result.Stress[i] += factor / a * (increment - volume_increment);
                for (std::size_t j = 0; j < 3; ++j) result.Tangent[i][j] += factor * b * (1.0 + volume_increment);
                result.Tangent[i][i] += factor * (1.0 + increment);
                const std::size_t j = i == 2 ? 0 : i + 1;
                result.Slopes[i] += factor * (1.0 + increment) * StretchPotentialUtilities::RelativeExponential(a * (rLogStretches[j] - rLogStretches[i]));
            }
        }
        return result;
    }

    /// Initial shear modulus
    static double GetShearModulus(const Properties& rProperties)
    {
        return OgdenPotential::GetShearModulus(rProperties);
    }

    /// Initial bulk modulus
    static double GetBulkModulus(const Properties& rProperties)
    {
        const Vector& r_moduli = rProperties[OGDEN_SHEAR_MODULI];
        const Vector& r_ratios = rProperties[OGDEN_POISSON_RATIOS];
        double modulus = 0.0;
        for (std::size_t k = 0; k < r_moduli.size(); ++k) modulus += 2.0 * r_moduli[k] * (r_ratios[k] / (1.0 - 2.0 * r_ratios[k]) + 1.0 / 3.0);
        return modulus;
    }

    static void Check(const Properties& rProperties)
    {
        StretchPotentialUtilities::CheckTerms(rProperties);
        KRATOS_ERROR_IF_NOT(rProperties.Has(OGDEN_POISSON_RATIOS)) << "OGDEN_POISSON_RATIOS is not defined in the properties." << std::endl;
        const Vector& r_ratios = rProperties[OGDEN_POISSON_RATIOS];
        KRATOS_ERROR_IF(r_ratios.size() != rProperties[OGDEN_SHEAR_MODULI].size()) << "OGDEN_POISSON_RATIOS must have a value for each term." << std::endl;
        for (const double ratio : r_ratios) KRATOS_ERROR_IF(ratio <= -1.0 || ratio >= 0.5) << "The values of OGDEN_POISSON_RATIOS must be between -1 and 0.5." << std::endl;
    }
};

} // namespace Kratos
